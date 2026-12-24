with Prima.Arith; use Prima.Arith;
with Prima.Certificates;
with Prima.Kernels; use Prima.Kernels;
with Prima.Reproducible;
with Prima.Sparse; use Prima.Sparse;

package body Prima.Pdhg with SPARK_Mode => On is

   --  Accepted steps before the step size is taken regardless of the curvature limit.
   Max_Step_Trials : constant := 60;

   --  The step size and primal weight stay within these ranges; a value outside is a
   --  numerical error. (The cap on the step size is what makes a curvature limit beyond Big
   --  act exactly as an infinite one would; see Step.)
   Max_Step : constant := 2.0 ** 200;
   subtype Step_Size_Value is Real range 0.0 .. Max_Step;
   subtype Weight_Value is Real range Tiny .. Big;

   type State (N, M : Count) is record
      X, Kty, X_Next, X_Bar, Dx, Sum_X, Sum_Kty, Avg_X, Avg_Kty, X_Restart, Host_X, Host_Kty :
        Real_Array (1 .. N) := [others => 0.0];
      Y, Kx, Y_Next, Kx_Bar, Dy, Kdx, Sum_Y, Sum_Kx, Avg_Y, Avg_Kx, Y_Restart, Host_Y, Host_Kx :
        Real_Array (1 .. M) := [others => 0.0];
      Step_Size        : Step_Size_Value := 0.0;
      Primal_Weight    : Weight_Value := 1.0;
      Weight_Sum       : Real := 0.0;
      Error_At_Restart : Real := 0.0;
      --  The last candidate error, or +inf when Last_Candidate_Infinite.
      Last_Candidate          : Real := 0.0;
      Last_Candidate_Infinite : Boolean := True;
      Rhs_Norm         : Real := 0.0;
      Objective_Norm   : Real := 0.0;
      --  Cleared by the first step whose result would leave Real.
      Ok               : Boolean := True;
   end record;

   type Counters is record
      Iteration       : Iteration_Count := 0;
      Restarts        : Iteration_Count := 0;
      Last_Restart_It : Iteration_Count := 0;
   end record;

   --  (1 + t**-0.6) * step size, and (1 - t**-0.3) * limit: the step-size rule's cap and
   --  proposal.
   function Cap_Of (P6 : Long_Float; Step_Size : Step_Size_Value) return Long_Float is
     ((1.0 + P6) * Step_Size)
     with Pre => P6 in 0.0 .. 1.0, Post => Cap_Of'Result in 0.0 .. 2.0 ** 202;
   function Rule_Of (P3 : Long_Float; Limit : Real) return Long_Float is
     ((1.0 - P3) * Limit)
     with Pre => P3 in 0.0 .. 1.0 and then Limit >= 0.0,
          Post => Rule_Of'Result in 0.0 .. Big;

   --  What every step relies on: the problem, its scaled form and the scaled matrix's
   --  transpose, all of one shape with the state.
   function Fits (P : LP; Sc : Scaled; KT : Matrix; St : State) return Boolean is
     (Valid (P) and then Valid (Sc.P) and then Valid (KT)
      and then Sc.N = P.N and then Sc.M = P.M
      and then KT.Rows = P.N and then KT.Cols = P.M
      and then St.N = P.N and then St.M = P.M);

   procedure Reset_Averages (St : in out State) is
   begin
      St.Weight_Sum := 0.0;
      St.Sum_X := [others => 0.0];
      St.Sum_Kty := [others => 0.0];
      St.Sum_Y := [others => 0.0];
      St.Sum_Kx := [others => 0.0];
   end Reset_Averages;

   --  Copy the current (or average) iterate to the host buffers in original coordinates and
   --  evaluate it against the original problem.
   procedure Evaluate_Vectors
     (P : LP; Sc : Scaled; KT : Matrix; St : in out State; Average : Boolean;
      E : out Kkt_Error)
     with Pre => Fits (P, Sc, KT, St), Post => St.N = St.N'Old and then St.M = St.M'Old
   is
      Eval_Ok : Boolean;
   begin
      for I in 1 .. P.N loop
         declare
            X   : constant Real := (if Average then St.Avg_X (I) else St.X (I));
            Kty : constant Real := (if Average then St.Avg_Kty (I) else St.Kty (I));
         begin
            Store (St.Host_X (I), Product (X, Sc.Col_Scale (I)), St.Ok);
            Store (St.Host_Kty (I), Quotient (Kty, Sc.Col_Scale (I)), St.Ok);
         end;
      end loop;
      for R in 1 .. P.M loop
         declare
            Y  : constant Real := (if Average then St.Avg_Y (R) else St.Y (R));
            Kx : constant Real := (if Average then St.Avg_Kx (R) else St.Kx (R));
         begin
            Store (St.Host_Y (R), Product (Y, Sc.Row_Scale (R)), St.Ok);
            Store (St.Host_Kx (R), Quotient (Kx, Sc.Row_Scale (R)), St.Ok);
         end;
      end loop;
      Evaluate_With (P, St.Host_X, St.Host_Y, St.Host_Kx, St.Host_Kty, E, Eval_Ok);
      St.Ok := St.Ok and then Eval_Ok;
   end Evaluate_Vectors;

   function Converged (St : State; Params : Pdhg_Params; E : Kkt_Error) return Boolean is
     (Kkt.Converged (E, St.Rhs_Norm, St.Objective_Norm, Params.Eps_Abs, Params.Eps_Rel));

   --  The error a restart is judged by, at the current primal weight.
   procedure Weighted_Error (St : in out State; E : Kkt_Error; Result : out Real) is
      W_Ok : Boolean;
   begin
      Weighted (E, St.Primal_Weight, Result, W_Ok);
      St.Ok := St.Ok and then W_Ok;
   end Weighted_Error;

   procedure Initialise (Sc : Scaled; KT : Matrix; St : in out State)
     with Pre => Valid (Sc.P) and then Valid (KT) and then KT.Rows = Sc.N
       and then KT.Cols = Sc.M and then St.N = Sc.N and then St.M = Sc.M,
     Post => St.N = St.N'Old and then St.M = St.M'Old
   is
      Bound, C_Norm, Q_Norm : Real;
      Ok1, Ok2, Ok3, Ok4 : Boolean;
   begin
      --  PDHG is stable only while eta ||K||_2 <= 1, so the first step comes from an upper
      --  bound on the spectral norm; the adaptive rule grows it from there.
      Spectral_Norm_Bound (Sc.P.A, Bound, Ok1);
      St.Ok := St.Ok and then Ok1;
      if Ok1 and then Bound > 0.0 then
         if Bound >= Tiny then
            declare
               V : constant Long_Float := Quotient (1.0, Bound);
            begin
               if V in 0.0 .. Max_Step then
                  St.Step_Size := V;
               else
                  St.Ok := False;
               end if;
            end;
         else
            St.Ok := False;
         end if;
      else
         St.Step_Size := 1.0;
      end if;
      Norm2 (Sc.P.Objective, C_Norm, Ok2);
      Norm2 (Sc.P.Rhs, Q_Norm, Ok3);
      St.Ok := St.Ok and then Ok2 and then Ok3;
      if C_Norm > 0.0 and then Q_Norm > 0.0 then
         if Q_Norm >= Tiny then
            declare
               W : constant Long_Float := Quotient (C_Norm, Q_Norm);
            begin
               if W in Tiny .. Big then
                  St.Primal_Weight := W;
               else
                  St.Ok := False;
               end if;
            end;
         else
            St.Ok := False;
         end if;
      else
         St.Primal_Weight := 1.0;
      end if;

      --  x starts at zero projected into the box; y at zero.
      for I in 1 .. Sc.N loop
         declare
            V : Real := 0.0;
         begin
            if Sc.P.Lower (I).Kind = Finite and then V < Sc.P.Lower (I).V then
               V := Sc.P.Lower (I).V;
            elsif Sc.P.Upper (I).Kind = Finite and then V > Sc.P.Upper (I).V then
               V := Sc.P.Upper (I).V;
            end if;
            St.X (I) := V;
         end;
      end loop;
      St.Y := [others => 0.0];
      Multiply (Sc.P.A, St.X, St.Kx, Ok4);
      St.Ok := St.Ok and then Ok4;
      Multiply (KT, St.Y, St.Kty, Ok4);
      St.Ok := St.Ok and then Ok4;
      St.X_Restart := St.X;
      St.Y_Restart := St.Y;
      Reset_Averages (St);
   end Initialise;

   procedure Accumulate (St : in out State; W : Real) is
   begin
      Add (St.Weight_Sum, W, St.Ok);
      Axpby_Into (W, St.X, 1.0, St.Sum_X, St.Ok);
      Axpby_Into (W, St.Y, 1.0, St.Sum_Y, St.Ok);
      Axpby_Into (W, St.Kx, 1.0, St.Sum_Kx, St.Ok);
      Axpby_Into (W, St.Kty, 1.0, St.Sum_Kty, St.Ok);
   end Accumulate;

   --  One PDHG step, retried with a smaller step size until the curvature allows it (or
   --  Max_Step_Trials times). Movement is 0 at a fixed point.
   procedure Step
     (Sc : Scaled; KT : Matrix; Iteration : Iteration_Count; St : in out State;
      Movement : out Real)
     with Pre => Valid (Sc.P) and then Valid (KT) and then KT.Rows = Sc.N
       and then KT.Cols = Sc.M and then St.N = Sc.N and then St.M = Sc.M
       and then Iteration < Max_Iteration_Limit,
     Post => St.N = St.N'Old and then St.M = St.M'Old
   is
      Trials : Natural := 0;
      Dx_Sq, Dy_Sq, Inter : Real;
      Mult_Ok : Boolean;
   begin
      Movement := 0.0;
      loop
         pragma Loop_Invariant (Trials < Max_Step_Trials);
         pragma Loop_Invariant (St.N = St.N'Loop_Entry and then St.M = St.M'Loop_Entry);
         Trials := Trials + 1;
         declare
            Tau_V   : constant Long_Float := Quotient (St.Step_Size, St.Primal_Weight);
            Sigma_V : constant Long_Float := Product (St.Step_Size, St.Primal_Weight);
         begin
            if abs Tau_V > Big or else abs Sigma_V > Big then
               St.Ok := False;
               return;
            end if;
            Primal_Step
              (St.X, St.Kty, Sc.P.Objective, Sc.P.Lower, Sc.P.Upper, Tau_V, St.X_Next, St.Ok);
            --  Extrapolate the primal before the dual sees it.
            Axpby (2.0, St.X_Next, -1.0, St.X, St.X_Bar, St.Ok);
            Multiply (Sc.P.A, St.X_Bar, St.Kx_Bar, Mult_Ok);
            St.Ok := St.Ok and then Mult_Ok;
            Dual_Step (St.Y, St.Kx_Bar, Sc.P.Rhs, Sigma_V, Sc.P.Num_Eq, St.Y_Next, St.Ok);
         end;
         Axpby (1.0, St.X_Next, -1.0, St.X, St.Dx, St.Ok);
         Axpby (1.0, St.Y_Next, -1.0, St.Y, St.Dy, St.Ok);
         --  K dx = (K xBar - K x) / 2, from the extrapolation: no extra sparse product.
         Axpby (0.5, St.Kx_Bar, -0.5, St.Kx, St.Kdx, St.Ok);
         Squared_Norm (St.Dx, Dx_Sq, St.Ok);
         Squared_Norm (St.Dy, Dy_Sq, St.Ok);
         if not St.Ok then
            return;
         end if;
         Store (Movement,
                0.5 * (Product (St.Primal_Weight, Dx_Sq) + Quotient (Dy_Sq, St.Primal_Weight)),
                St.Ok);
         if not St.Ok or else Movement = 0.0 then
            return;
         end if;

         Dot (St.Dy, St.Kdx, Inter, St.Ok);
         declare
            Interaction : constant Real := abs Inter;
            --  The curvature limit movement / interaction, infinite when nothing interacts.
            --  A finite limit beyond Big is taken as infinite too, which changes nothing: the
            --  rule's proposal then exceeds the cap (the step size being below 2**200), and
            --  the step is accepted, exactly as with an infinite limit.
            Limit : Real := 0.0;
            Limit_Infinite : Boolean := False;
            T : constant Long_Float := Long_Float (Iteration + 1);
            P3, P6 : Long_Float;
            Ok3, Ok6 : Boolean;
            Proposed : Long_Float := 0.0;
            Has_Proposal : Boolean := True;
            Accepted : Boolean;
         begin
            if Interaction = 0.0 then
               Limit_Infinite := True;
            elsif Interaction >= Tiny then
               declare
                  L : constant Long_Float := Quotient (Movement, Interaction);
               begin
                  if L in 0.0 .. Big then
                     Limit := L;
                  else
                     Limit_Infinite := True;
                  end if;
               end;
            else
               St.Ok := False;
               return;
            end if;

            --  Converge towards the largest step the measured curvature allows, but never grow
            --  faster than the cap, so one lucky iteration cannot blow the step size up.
            if not (T in 1.0 .. Big) then
               St.Ok := False;  --  Unreachable: an iteration count plus one.
               return;
            end if;
            Reproducible.Pow (T, -0.3, P3, Ok3);
            Reproducible.Pow (T, -0.6, P6, Ok6);
            if not (Ok3 and then Ok6 and then P3 in 0.0 .. 1.0 and then P6 in 0.0 .. 1.0) then
               St.Ok := False;  --  Unreachable: t >= 1, so t**-0.3 and t**-0.6 lie in (0, 1].
               return;
            end if;
            declare
               Cap : constant Long_Float := Cap_Of (P6, St.Step_Size);
            begin
               if Limit_Infinite then
                  --  (1 - t**-0.3) * inf: NaN when t = 1, which leaves the step size alone;
                  --  else inf, and the minimum is the cap.
                  if 1.0 - P3 > 0.0 then
                     Proposed := Cap;
                  else
                     Has_Proposal := False;
                  end if;
               else
                  Proposed := Reproducible.Min (Rule_Of (P3, Limit), Cap);
               end if;
            end;
            Accepted := Limit_Infinite or else St.Step_Size <= Limit
              or else Trials >= Max_Step_Trials;
            if Accepted then
               --  K xNext = (K xBar + K x) / 2, again from the extrapolation.
               Axpby_Into (0.5, St.Kx_Bar, 0.5, St.Kx, St.Ok);
               St.X := St.X_Next;
               St.Y := St.Y_Next;
               Multiply (KT, St.Y, St.Kty, Mult_Ok);
               St.Ok := St.Ok and then Mult_Ok;
               Accumulate (St, St.Step_Size);
            end if;
            if Has_Proposal and then Proposed > 0.0 then
               if Proposed <= Max_Step then
                  St.Step_Size := Proposed;
               else
                  St.Ok := False;
               end if;
            end if;
            exit when Accepted or else not St.Ok;
         end;
      end loop;
   end Step;

   procedure Evaluate_Average
     (P : LP; Sc : Scaled; KT : Matrix; St : in out State; E : out Kkt_Error)
     with Pre => Fits (P, Sc, KT, St), Post => St.N = St.N'Old and then St.M = St.M'Old
   is
      Inv : Real := 0.0;
   begin
      if St.Weight_Sum >= Tiny then
         Store (Inv, Quotient (1.0, St.Weight_Sum), St.Ok);
      else
         St.Ok := False;
      end if;
      Scale (Inv, St.Sum_X, St.Avg_X, St.Ok);
      Scale (Inv, St.Sum_Y, St.Avg_Y, St.Ok);
      Scale (Inv, St.Sum_Kx, St.Avg_Kx, St.Ok);
      Scale (Inv, St.Sum_Kty, St.Avg_Kty, St.Ok);
      Evaluate_Vectors (P, Sc, KT, St, True, E);
   end Evaluate_Average;

   function Should_Restart
     (St : State; C : Counters; Params : Pdhg_Params; Candidate : Real) return Boolean
   is
      Sufficient : constant Boolean :=
        Candidate <= Params.Restart_Sufficient_Reduction * St.Error_At_Restart;
      Necessary : constant Boolean :=
        Candidate <= Params.Restart_Necessary_Reduction * St.Error_At_Restart
        and then not St.Last_Candidate_Infinite and then Candidate > St.Last_Candidate;
      --  Both counts are below 2**53, so the difference is exact either way.
      Artificial : constant Boolean :=
        Long_Float (C.Iteration) - Long_Float (C.Last_Restart_It)
          >= Params.Restart_Artificial_Fraction * Long_Float (C.Iteration);
   begin
      return Sufficient or else Necessary or else Artificial;
   end Should_Restart;

   procedure Restart_At
     (P : LP; Sc : Scaled; KT : Matrix; Params : Pdhg_Params; St : in out State;
      C : in out Counters; Use_Average : Boolean)
     with Pre => Fits (P, Sc, KT, St) and then Valid (Params)
       and then C.Restarts < Max_Iteration_Limit,
     Post => St.N = St.N'Old and then St.M = St.M'Old and then C.Iteration = C.Iteration'Old
       and then C.Restarts = C.Restarts'Old + 1
   is
      Primal_Sq, Dual_Sq : Real;
      E : Kkt_Error;
   begin
      if Use_Average then
         St.X := St.Avg_X;
         St.Y := St.Avg_Y;
         St.Kx := St.Avg_Kx;
         St.Kty := St.Avg_Kty;
      end if;
      Axpby (1.0, St.X, -1.0, St.X_Restart, St.Dx, St.Ok);
      Axpby (1.0, St.Y, -1.0, St.Y_Restart, St.Dy, St.Ok);
      Squared_Norm (St.Dx, Primal_Sq, St.Ok);
      Squared_Norm (St.Dy, Dual_Sq, St.Ok);
      declare
         Primal_Moved : constant Long_Float := Reproducible.Sqrt (Primal_Sq);
         Dual_Moved   : constant Long_Float := Reproducible.Sqrt (Dual_Sq);
      begin
         if Primal_Moved > 0.0 and then Dual_Moved > 0.0 then
            if Primal_Moved < Tiny then
               St.Ok := False;
            else
               declare
                  Theta : constant Real := Params.Primal_Weight_Smoothing;
                  Ratio : constant Long_Float := Quotient (Dual_Moved, Primal_Moved);
                  A, B : Long_Float;
                  Ok_A, Ok_B : Boolean;
               begin
                  --  A power mean of the measured ratio and the current weight, as the Scala
                  --  solver computes it: exp (theta ln a + (1 - theta) ln w) without a log.
                  if Ratio in Tiny .. Big then
                     Reproducible.Pow (Ratio, Theta, A, Ok_A);
                     Reproducible.Pow (St.Primal_Weight, 1.0 - Theta, B, Ok_B);
                     if Ok_A and then Ok_B and then abs A <= Big and then abs B <= Big then
                        declare
                           Next : constant Long_Float := Product (A, B);
                        begin
                           if Next in Tiny .. Big then
                              St.Primal_Weight := Next;
                           elsif Next > 0.0 then
                              St.Ok := False;
                           end if;
                        end;
                     else
                        St.Ok := False;
                     end if;
                  else
                     St.Ok := False;
                  end if;
               end;
            end if;
         end if;
      end;
      St.X_Restart := St.X;
      St.Y_Restart := St.Y;
      Reset_Averages (St);
      C.Restarts := C.Restarts + 1;
      C.Last_Restart_It := C.Iteration;
      Evaluate_Vectors (P, Sc, KT, St, False, E);
      declare
         Error : Real;
      begin
         Weighted_Error (St, E, Error);
         St.Error_At_Restart := Error;
      end;
      St.Last_Candidate_Infinite := True;
   end Restart_At;

   --  Every Evaluation_Frequency iterations: converged or certified, on the current iterate or
   --  the average, ends the solve; otherwise perhaps restart.
   procedure Checkpoint
     (P : LP; Sc : Scaled; KT : Matrix; Params : Pdhg_Params; St : in out State;
      C : in out Counters; Done : out Boolean; Status : out Solve_Status; E : out Kkt_Error)
     with Pre => Fits (P, Sc, KT, St) and then Valid (Params)
       and then C.Restarts < Max_Iteration_Limit,
     Post => St.N = St.N'Old and then St.M = St.M'Old and then C.Iteration = C.Iteration'Old
       and then C.Restarts <= C.Restarts'Old + 1
   is
      use Prima.Certificates;
      Mult_Ok : Boolean;
      Current, Avg : Kkt_Error;
      Current_Error : Real;
      Average_Error : Real := 0.0;
      Have_Average : constant Boolean := St.Weight_Sum > 0.0;
      Cls : Classification;
   begin
      Done := True;
      Status := Numerical_Error;
      --  Recompute K x rather than trust the incremental update's accumulated rounding.
      Multiply (Sc.P.A, St.X, St.Kx, Mult_Ok);
      St.Ok := St.Ok and then Mult_Ok;
      Evaluate_Vectors (P, Sc, KT, St, False, Current);
      E := Current;
      if not St.Ok then
         return;
      end if;
      if Converged (St, Params, Current) then
         Status := Optimal;
         return;
      end if;
      Cls := Classify (P, St.Host_X, St.Host_Y, Params.Infeasibility_Tolerance,
                     St.Host_Kx, St.Host_Kty);
      if Cls /= None then
         Status := (if Cls = Primal_Infeasible then Primal_Infeasible else Dual_Infeasible);
         return;
      end if;
      Weighted_Error (St, Current, Current_Error);
      if Have_Average then
         Evaluate_Average (P, Sc, KT, St, Avg);
         if not St.Ok then
            E := Avg;
            return;
         end if;
         if Converged (St, Params, Avg) then
            Status := Optimal;
            E := Avg;
            return;
         end if;
         --  The average is tested for a certificate too, as in Scala's Pdhg.checkpoint (#27):
         --  the current iterate can orbit the Farkas ray while the average settles on it.
         --  Evaluate_Average has just left the average in the host buffers, so Classify reads
         --  it and Finish returns it as the certificate.
         Cls := Classify (P, St.Host_X, St.Host_Y, Params.Infeasibility_Tolerance,
                        St.Host_Kx, St.Host_Kty);
         if Cls /= None then
            Status := (if Cls = Primal_Infeasible then Primal_Infeasible else Dual_Infeasible);
            E := Avg;
            return;
         end if;
         Weighted_Error (St, Avg, Average_Error);
      end if;
      if not St.Ok then
         return;
      end if;
      declare
         --  Without an average its error is +inf: never used, and the candidate is the
         --  current error.
         Use_Average : constant Boolean := Have_Average and then Average_Error < Current_Error;
         Candidate : constant Real :=
           (if Have_Average then Reproducible.Min (Current_Error, Average_Error)
            else Current_Error);
      begin
         if Should_Restart (St, C, Params, Candidate) then
            Restart_At (P, Sc, KT, Params, St, C, Use_Average);
         else
            St.Last_Candidate := Candidate;
            St.Last_Candidate_Infinite := False;
         end if;
      end;
      Done := not St.Ok;
   end Checkpoint;

   --  The host buffers already hold the iterate this status refers to, in original
   --  coordinates, because every terminal path evaluates last.
   procedure Finish
     (P : LP; St : State; C : Counters; Status : Solve_Status; E : Kkt_Error;
      S : out Solution)
     with Pre => St.N = P.N and then St.M = P.M and then S.N = P.N and then S.M = P.M,
          Post => S.Iterations = C.Iteration
   is
      Ok : Boolean := True;
   begin
      S.Reduced_Costs := [others => 0.0];
      for I in 1 .. P.N loop
         Store (S.Reduced_Costs (I), P.Objective (I) - St.Host_Kty (I), Ok);
      end loop;
      S.Status := (if Ok and then St.Ok then Status else Numerical_Error);
      S.Primal := St.Host_X;
      S.Dual := St.Host_Y;
      S.Objective_Value := E.Primal_Objective;
      S.Dual_Objective_Value := E.Dual_Objective;
      S.Iterations := C.Iteration;
      S.Restarts := C.Restarts;
      S.Kkt := E;
      S.Final_Step_Size := St.Step_Size;
      S.Final_Primal_Weight := St.Primal_Weight;
   end Finish;

   procedure Run (P : LP; Params : Pdhg_Params; Sc : Scaled; KT : Matrix; S : out Solution)
     with Pre => Valid (P) and then Valid (Params) and then Valid (Sc.P) and then Valid (KT)
       and then Sc.N = P.N and then Sc.M = P.M and then KT.Rows = P.N and then KT.Cols = P.M
       and then S.N = P.N and then S.M = P.M,
     Post => S.Iterations <= Params.Max_Iterations
   is
      St : State (P.N, P.M);
      C  : Counters;
      Initial, E : Kkt_Error;
      Movement : Real;
      Done : Boolean := False;
      Status : Solve_Status := Numerical_Error;
      Norm_Ok : Boolean;
   begin
      Norm2 (P.Rhs, St.Rhs_Norm, Norm_Ok);
      St.Ok := St.Ok and then Norm_Ok;
      Norm2 (P.Objective, St.Objective_Norm, Norm_Ok);
      St.Ok := St.Ok and then Norm_Ok;
      Initialise (Sc, KT, St);
      Evaluate_Vectors (P, Sc, KT, St, False, Initial);
      E := Initial;
      if not St.Ok then
         Finish (P, St, C, Numerical_Error, E, S);
         return;
      end if;
      if Converged (St, Params, Initial) then
         Finish (P, St, C, Optimal, Initial, S);
         return;
      end if;
      declare
         Error : Real;
      begin
         Weighted_Error (St, Initial, Error);
         St.Error_At_Restart := Error;
      end;

      while not Done loop
         pragma Loop_Invariant (St.N = P.N and then St.M = P.M);
         pragma Loop_Invariant (C.Iteration < Params.Max_Iterations);
         pragma Loop_Invariant (C.Restarts <= C.Iteration);
         if not St.Ok then
            Status := Numerical_Error;
            exit;
         end if;
         Step (Sc, KT, C.Iteration, St, Movement);
         C.Iteration := C.Iteration + 1;
         if not St.Ok then
            Status := Numerical_Error;
            Done := True;
         elsif Movement = 0.0 then
            --  A fixed point is a saddle point of the Lagrangian; whether it is optimal is
            --  decided on a freshly computed K x.
            declare
               Mult_Ok : Boolean;
            begin
               Multiply (Sc.P.A, St.X, St.Kx, Mult_Ok);
               St.Ok := St.Ok and then Mult_Ok;
            end;
            Evaluate_Vectors (P, Sc, KT, St, False, E);
            Status := (if St.Ok and then Converged (St, Params, E) then Optimal
                       else Numerical_Error);
            Done := True;
         elsif C.Iteration mod Params.Evaluation_Frequency = 0 then
            Checkpoint (P, Sc, KT, Params, St, C, Done, Status, E);
         end if;
         if not Done and then C.Iteration >= Params.Max_Iterations then
            Evaluate_Vectors (P, Sc, KT, St, False, E);
            Status := Iteration_Limit;
            Done := True;
         end if;
      end loop;
      Finish (P, St, C, Status, E, S);
   end Run;

   procedure Solve (P : LP; Params : Pdhg_Params; S : out Solution) is
      Sc : Scaled (P.N, P.M, P.Nnz);
   begin
      S := (N => P.N, M => P.M, others => <>);
      Scale (P, Params.Scaling, Sc);
      if not Sc.Ok then
         return;
      end if;
      declare
         KT : constant Matrix := Transpose (Sc.P.A);
      begin
         if Valid (KT) then
            Run (P, Params, Sc, KT, S);
         end if;
      end;
   end Solve;

end Prima.Pdhg;
