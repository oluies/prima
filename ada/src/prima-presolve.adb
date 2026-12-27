with Prima.Arith; use Prima.Arith;
with Prima.Kkt;
with Prima.Reproducible; use Prima.Reproducible;
with Prima.Sparse; use Prima.Sparse;

package body Prima.Presolve with SPARK_Mode => On is

   --  Everything the passes change, with room for one log entry per column and per row (each
   --  is removed at most once).
   type Work (N, M : Count; U : Undo_Count) is record
      Col_Alive   : Bool_Array (1 .. N) := [others => True];
      Row_Alive   : Bool_Array (1 .. M) := [others => True];
      --  Contribution of already-fixed variables, subtracted from each row's right-hand side.
      Fixed_Shift : Real_Array (1 .. M) := [others => 0.0];
      Fixed_Value : Real_Array (1 .. N) := [others => 0.0];
      Log         : Undo_Array (1 .. U) := [others => (others => <>)];
      Log_Length  : Undo_Count := 0;
      Statistics  : Stats;
      Infeasible  : Boolean := False;
      --  An improving direction was removed with its column: the original is unbounded if the
      --  rest is feasible, which only the reduced solve can say.
      Unbounded_If_Feasible : Boolean := False;
      Ok          : Boolean := True;
   end record;

   --  A log entry that indexes a problem of N columns and M rows.
   function Entry_Ok (E : Undo; N, M : Count) return Boolean is
     (E.Index <= (if E.Kind in Fixed_Column | Empty_Column then N else M)
      and then (if E.Kind = Singleton_Row then E.Column <= N));

   function Log_Ok (W : Work; N, M : Count) return Boolean is
     (W.Log_Length <= W.U
      and then (for all K in 1 .. W.Log_Length => Entry_Ok (W.Log (K), N, M)));

   --  The bounds as the passes have tightened them are kept apart from the rest of the work, so
   --  that the passes that only read them take them as in parameters.
   function Fits (P : LP; T : Matrix; Lower, Upper : Ext_Array; W : Work) return Boolean is
     (Valid (P) and then Valid (T) and then T.Rows = P.N and then T.Cols = P.M
      and then W.N = P.N and then W.M = P.M and then W.U = P.N + P.M
      and then Lower'First = 1 and then Lower'Last = P.N
      and then Valid_Box (Lower, Upper) and then Log_Ok (W, P.N, P.M));

   procedure Push (W : in out Work; Entry_Value : Undo; N, M : Count)
     with Pre => Log_Ok (W, N, M) and then Entry_Ok (Entry_Value, N, M),
          Post => Log_Ok (W, N, M)
   is
   begin
      if W.Log_Length < W.U then
         W.Log_Length := W.Log_Length + 1;
         W.Log (W.Log_Length) := Entry_Value;
      else
         W.Ok := False;  --  Unreachable: each column and row is logged at most once.
      end if;
   end Push;

   procedure Bump (C : in out Count; Ok : in out Boolean) is
   begin
      if C < Max_Size then
         C := C + 1;
      else
         Ok := False;  --  Unreachable: a count of removed rows or columns.
      end if;
   end Bump;

   --  The live entries of row R: how many, and the first one.
   procedure Row_Live
     (A : Matrix; W : Work; R : Pos; Live : out Count; First_Col : out Pos;
      First_Value : out Real)
     with Pre => Valid (A) and then R <= A.Rows and then W.N = A.Cols,
          Post => First_Col <= A.Cols or else Live = 0
   is
   begin
      Live := 0;
      First_Col := 1;
      First_Value := 0.0;
      for K in A.Row_Ptr (R - 1) + 1 .. A.Row_Ptr (R) loop
         pragma Loop_Invariant (Live <= K - 1);
         pragma Loop_Invariant (First_Col <= A.Cols or else Live = 0);
         if W.Col_Alive (A.Col_Idx (K)) then
            if Live = 0 then
               First_Col := A.Col_Idx (K);
               First_Value := A.Values (K);
            end if;
            Live := Live + 1;
         end if;
      end loop;
   end Row_Live;

   --  Whether column C has an entry in a live row.
   function Column_Live (T : Matrix; W : Work; C : Pos) return Boolean
     with Pre => Valid (T) and then C <= T.Rows and then W.M = T.Cols
   is
   begin
      for K in T.Row_Ptr (C - 1) + 1 .. T.Row_Ptr (C) loop
         if W.Row_Alive (T.Col_Idx (K)) then
            return True;
         end if;
      end loop;
      return False;
   end Column_Live;

   --  max (lo, b) and min (hi, b) for a finite b, with Java's max and min on finite operands.
   function Max_With (Lo : Ext; B : Real) return Ext is
     (if Lo.Kind = Finite then Fin (Max (Lo.V, B)) elsif Lo.Kind = Neg_Inf then Fin (B)
      else Lo);
   function Min_With (Hi : Ext; B : Real) return Ext is
     (if Hi.Kind = Finite then Fin (Min (Hi.V, B)) elsif Hi.Kind = Pos_Inf then Fin (B)
      else Hi);

   --  lo > hi for a lower and an upper bound: false whenever either is infinite.
   function Above (Lo, Hi : Ext) return Boolean is
     (Lo.Kind = Finite and then Hi.Kind = Finite and then Lo.V > Hi.V);

   --  Whether column C, fixed at Value, can be folded into its live rows. Folding moves
   --  a * Value to each row's right-hand side; where the shift, or the right-hand side it
   --  leaves, would not be a Real, the column stays in the problem. (Rust asks whether the
   --  right-hand side is finite, as its values run to the end of binary64; a Real ends at Big.)
   function Foldable (P : LP; T : Matrix; W : Work; C : Pos; Value : Real) return Boolean
     with Pre => Valid (P) and then Valid (T) and then T.Rows = P.N and then T.Cols = P.M
       and then W.M = P.M and then C <= P.N
   is
   begin
      for K in T.Row_Ptr (C - 1) + 1 .. T.Row_Ptr (C) loop
         if W.Row_Alive (T.Col_Idx (K)) then
            declare
               Shift : constant Long_Float :=
                 W.Fixed_Shift (T.Col_Idx (K)) + Product (T.Values (K), Value);
            begin
               if abs Shift > Big or else abs (P.Rhs (T.Col_Idx (K)) - Shift) > Big then
                  return False;
               end if;
            end;
         end if;
      end loop;
      return True;
   end Foldable;

   procedure Fix_Columns
     (P : LP; T : Matrix; Lower, Upper : Ext_Array; W : in out Work; Changed : in out Boolean)
     with Pre => Fits (P, T, Lower, Upper, W), Post => Fits (P, T, Lower, Upper, W)
   is
   begin
      for C in 1 .. P.N loop
         pragma Loop_Invariant (Log_Ok (W, P.N, P.M));
         exit when W.Infeasible;
         --  Variables pinned by their own bounds carry no freedom.
         if W.Col_Alive (C) and then Lower (C).Kind = Finite
           and then Upper (C).Kind = Finite and then Lower (C).V = Upper (C).V
           and then Foldable (P, T, W, C, Lower (C).V)
         then
            declare
               Value : constant Real := Lower (C).V;
            begin
               W.Col_Alive (C) := False;
               W.Fixed_Value (C) := Value;
               Bump (W.Statistics.Fixed_Columns, W.Ok);
               Push (W, (Kind => Fixed_Column, Index => C, Value => Value, others => <>),
                     P.N, P.M);
               for K in T.Row_Ptr (C - 1) + 1 .. T.Row_Ptr (C) loop
                  pragma Loop_Invariant (Log_Ok (W, P.N, P.M));
                  if W.Row_Alive (T.Col_Idx (K)) then
                     Add (W.Fixed_Shift (T.Col_Idx (K)), T.Values (K) * Value, W.Ok);
                  end if;
               end loop;
               Changed := True;
            end;
         end if;
      end loop;
   end Fix_Columns;

   procedure Reduce_Rows
     (P : LP; T : Matrix; Lower, Upper : in out Ext_Array; W : in out Work;
      Changed : in out Boolean)
     with Pre => Fits (P, T, Lower, Upper, W), Post => Fits (P, T, Lower, Upper, W)
   is
   begin
      for R in 1 .. P.M loop
         pragma Loop_Invariant (Log_Ok (W, P.N, P.M) and then Valid_Box (Lower, Upper));
         exit when W.Infeasible;
         if W.Row_Alive (R) then
            declare
               Live : Count;
               Col  : Pos;
               A    : Real;
               Adjusted : constant Long_Float := P.Rhs (R) - W.Fixed_Shift (R);
               Is_Equality : constant Boolean := R <= P.Num_Eq;
            begin
               Row_Live (P.A, W, R, Live, Col, A);
               if Live = 0 then
                  declare
                     --  Scaled, not absolute: Adjusted carries the rounding of every fixed
                     --  column in the row, which grows with the row's magnitude. (The
                     --  magnitude is always finite here.)
                     Magnitude : constant Long_Float :=
                       Max (abs P.Rhs (R), abs W.Fixed_Shift (R));
                     Scale : constant Long_Float := 1.0e-9 * Max (1.0, Magnitude);
                     Holds : constant Boolean :=
                       (if Is_Equality then abs Adjusted <= Scale else Adjusted <= Scale);
                  begin
                     if not Holds then
                        W.Infeasible := True;
                     else
                        W.Row_Alive (R) := False;
                        Bump (W.Statistics.Empty_Rows, W.Ok);
                        Push (W, (Kind => Empty_Row, Index => R, others => <>),
                              P.N, P.M);
                        Changed := True;
                     end if;
                  end;
               elsif Live = 1 then
                  --  One entry: a bound on that variable in disguise. Unless the bound is not
                  --  a Real, or the coefficient is too small for the division to be known not
                  --  to overflow; then the row stays. (Rust keeps the row when the bound is
                  --  not finite. An Adjusted beyond Big stays too, and Build reports it.)
                  if abs Adjusted <= Big and then abs A >= Tiny
                    and then abs Quotient (Adjusted, A) <= Big
                  then
                     declare
                        Bound : constant Real := Quotient (Adjusted, A);
                        Lo : Ext := Lower (Col);
                        Hi : Ext := Upper (Col);
                     begin
                        if Is_Equality then
                           Lo := Max_With (Lo, Bound);
                           Hi := Min_With (Hi, Bound);
                        elsif A > 0.0 then
                           Lo := Max_With (Lo, Bound);
                        else
                           Hi := Min_With (Hi, Bound);
                        end if;
                        declare
                           --  Infinite operands are compared directly.
                           Contradictory : constant Boolean :=
                             (if Lo.Kind /= Finite or else Hi.Kind /= Finite then Above (Lo, Hi)
                              else Lo.V > Hi.V + 1.0e-9 * Max (1.0, Max (abs Lo.V, abs Hi.V)));
                        begin
                           if Contradictory then
                              W.Infeasible := True;
                           else
                              Lower (Col) := Lo;
                              --  max (hi, lo): +inf stays, and -inf never wins.
                              Upper (Col) :=
                                (if Hi.Kind = Finite and then Lo.Kind = Finite
                                 then Fin (Max (Hi.V, Lo.V)) else Hi);
                              W.Row_Alive (R) := False;
                              Bump (W.Statistics.Singleton_Rows, W.Ok);
                              Push (W, (Kind => Singleton_Row, Index => R, Column => Col,
                                        Coefficient => A, Bound => Bound, others => <>), P.N, P.M);
                              Changed := True;
                           end if;
                        end;
                     end;
                  end if;
               end if;
            end;
         end if;
      end loop;
   end Reduce_Rows;

   procedure Empty_Columns
     (P : LP; T : Matrix; Lower, Upper : Ext_Array; W : in out Work; Changed : in out Boolean)
     with Pre => Fits (P, T, Lower, Upper, W), Post => Fits (P, T, Lower, Upper, W)
   is
   begin
      for C in 1 .. P.N loop
         pragma Loop_Invariant (Log_Ok (W, P.N, P.M));
         exit when W.Infeasible;
         --  Variables in no surviving row are decided by their cost alone.
         if W.Col_Alive (C) and then not Column_Live (T, W, C) then
            declare
               Cost : constant Real := P.Objective (C);
               At_Bound : constant Ext :=
                 (if Cost > 0.0 then Lower (C)
                  elsif Cost < 0.0 then Upper (C)
                  elsif Lower (C).Kind = Finite then Lower (C)
                  elsif Upper (C).Kind = Finite then Upper (C)
                  else Fin (0.0));
            begin
               W.Col_Alive (C) := False;
               Bump (W.Statistics.Empty_Columns, W.Ok);
               if At_Bound.Kind /= Finite then
                  --  The objective runs away along this column. Unbounded only if the rest is
                  --  feasible, which the reduced solve settles.
                  W.Unbounded_If_Feasible := True;
                  --  Down when the cost is positive (the lower bound is the infinite one).
                  --  Restored at zero, or at the bound nearest it: a solve that ends without
                  --  a conclusion still returns a point, and that point is inside the box.
                  Push (W, (Kind => Empty_Column, Index => C,
                            Value => (if Lower (C).Kind = Finite and then Lower (C).V > 0.0
                                      then Lower (C).V
                                      elsif Upper (C).Kind = Finite and then Upper (C).V < 0.0
                                      then Upper (C).V
                                      else 0.0),
                            Reduced_Cost => Cost,
                            Direction => (if Cost > 0.0 then -1.0 else 1.0), others => <>),
                        P.N, P.M);
               else
                  W.Fixed_Value (C) := At_Bound.V;
                  Push (W, (Kind => Empty_Column, Index => C, Value => At_Bound.V,
                            Reduced_Cost => Cost, others => <>), P.N, P.M);
               end if;
               Changed := True;
            end;
         end if;
      end loop;
   end Empty_Columns;

   --  The reduced problem's parts, from the work left by the passes: its rows' triplets in
   --  order, renumbered, and every vector.
   function Count_Of (B : Bool_Array) return Count
     with Post => Count_Of'Result <= B'Length
   is
      C : Count := 0;
   begin
      for I in B'Range loop
         pragma Loop_Invariant (C <= I - B'First);
         if B (I) then
            C := C + 1;
         end if;
      end loop;
      return C;
   end Count_Of;

   function Build
     (P : LP; Lower, Upper : Ext_Array; W : Work; RN, RM : Count; Reduced_A : Matrix)
      return Presolve_Result
     with Pre => Valid (P) and then W.N = P.N and then W.M = P.M and then W.U = P.N + P.M
       and then Lower'First = 1 and then Lower'Last = P.N
       and then Valid_Box (Lower, Upper) and then W.Log_Length <= W.U
       and then Reduced_A.Rows = RM and then Reduced_A.Cols = RN
       and then RN = Count_Of (W.Col_Alive) and then RM = Count_Of (W.Row_Alive),
     Post => Build'Result.N = P.N and then Build'Result.M = P.M
   is
   begin
      return R : Presolve_Result (P.N, P.M, RN, RM, Reduced_A.Nnz, W.Log_Length) do
         R.Statistics := W.Statistics;
         R.Log := W.Log (1 .. W.Log_Length);
         R.Unbounded_If_Feasible := W.Unbounded_If_Feasible;
         R.Proven_Infeasible := False;
         R.Ok := W.Ok and then Valid (Reduced_A);
         R.Reduced.A := Reduced_A;
         R.Column_Map := [others => 1];
         R.Row_Map := [others => 1];
         R.Reduced.Objective := [others => 0.0];
         R.Reduced.Lower := [others => Minus_Infinity];
         R.Reduced.Upper := [others => Plus_Infinity];
         R.Reduced.Rhs := [others => 0.0];
         R.Reduced.Num_Eq := 0;
         --  Fixed variables contribute a constant to the objective. Where it is beyond Big it
         --  is left out: the reduced problem has the same solutions without it, and Restore
         --  reports the numerical error where the original's objective is what was asked for.
         R.Reduced.Offset := P.Offset;
         declare
            Offset : Real := P.Offset;
            Offset_Ok : Boolean := True;
         begin
            for I in 1 .. P.N loop
               if not W.Col_Alive (I) then
                  Add (Offset, P.Objective (I) * W.Fixed_Value (I), Offset_Ok);
               end if;
            end loop;
            if Offset_Ok then
               R.Reduced.Offset := Offset;
            end if;
         end;
         declare
            J : Count := 0;
         begin
            for Old in 1 .. P.N loop
               if W.Col_Alive (Old) then
                  if J < RN then
                     J := J + 1;
                     R.Column_Map (J) := Old;
                     R.Reduced.Objective (J) := P.Objective (Old);
                     R.Reduced.Lower (J) := Lower (Old);
                     R.Reduced.Upper (J) := Upper (Old);
                  else
                     R.Ok := False;  --  Unreachable: RN columns are alive.
                  end if;
               end if;
            end loop;
         end;
         declare
            I : Count := 0;
         begin
            for Old in 1 .. P.M loop
               if W.Row_Alive (Old) then
                  if I < RM then
                     I := I + 1;
                     R.Row_Map (I) := Old;
                     Store (R.Reduced.Rhs (I), P.Rhs (Old) - W.Fixed_Shift (Old), R.Ok);
                     if Old <= P.Num_Eq then
                        R.Reduced.Num_Eq := I;
                     end if;
                  else
                     R.Ok := False;  --  Unreachable: RM rows are alive.
                  end if;
               end if;
            end loop;
         end;
         if not Valid (R) then
            R.Ok := False;
         end if;
      end return;
   end Build;

   --  The reduced matrix from the Total live entries of the live rows, renumbered by
   --  Old_To_New and Row_Of.
   function Assemble_With
     (P : LP; Lower, Upper : Ext_Array; W : Work; RN, RM : Count;
      Old_To_New, Row_Of : Count_Array; Total : Count) return Presolve_Result
     with Pre => Valid (P) and then W.N = P.N and then W.M = P.M and then W.U = P.N + P.M
       and then Lower'First = 1 and then Lower'Last = P.N
       and then Valid_Box (Lower, Upper) and then W.Log_Length <= W.U
       and then RN = Count_Of (W.Col_Alive) and then RM = Count_Of (W.Row_Alive)
       and then Old_To_New'First = 1 and then Old_To_New'Last = P.N
       and then Row_Of'First = 1 and then Row_Of'Last = P.M
       and then (for all J in 1 .. P.N => (if W.Col_Alive (J) then Old_To_New (J) in 1 .. RN))
       and then (for all I in 1 .. P.M => (if W.Row_Alive (I) then Row_Of (I) in 1 .. RM)),
     Post => Assemble_With'Result.N = P.N and then Assemble_With'Result.M = P.M
   is
      TR : Pos_Array (1 .. Total) := [others => 1];
      TC : Pos_Array (1 .. Total) := [others => 1];
      TV : Real_Array (1 .. Total) := [others => 0.0];
      K2 : Count := 0;
   begin
      --  (A live entry exists only if a live row and a live column do, so the initial 1s are
      --  indices into the reduced problem.)
      if Total > 0 and then (RN = 0 or else RM = 0) then
         return Build (P, Lower, Upper, W, RN, RM,
                       From_Triplets (RM, RN, TR (1 .. 0), TC (1 .. 0), TV (1 .. 0)));
      end if;
      for R in 1 .. P.M loop
         pragma Loop_Invariant (for all I in 1 .. Total => TR (I) <= RM and then TC (I) <= RN);
         if W.Row_Alive (R) then
            for K in P.A.Row_Ptr (R - 1) + 1 .. P.A.Row_Ptr (R) loop
               pragma Loop_Invariant
                 (for all I in 1 .. Total => TR (I) <= RM and then TC (I) <= RN);
               if W.Col_Alive (P.A.Col_Idx (K)) and then K2 < Total then
                  K2 := K2 + 1;
                  TR (K2) := Row_Of (R);
                  TC (K2) := Old_To_New (P.A.Col_Idx (K));
                  TV (K2) := P.A.Values (K);
               end if;
            end loop;
         end if;
      end loop;
      return Build (P, Lower, Upper, W, RN, RM, From_Triplets (RM, RN, TR, TC, TV));
   end Assemble_With;

   --  Renumber what survives, keeping a map back to the original indices, and build the
   --  reduced problem: its rows keep their order, so the equalities stay first.
   function Assemble (P : LP; Lower, Upper : Ext_Array; W : Work) return Presolve_Result
     with Pre => Valid (P) and then W.N = P.N and then W.M = P.M and then W.U = P.N + P.M
       and then Lower'First = 1 and then Lower'Last = P.N
       and then Valid_Box (Lower, Upper) and then W.Log_Length <= W.U,
     Post => Assemble'Result.N = P.N and then Assemble'Result.M = P.M
   is
      RN : constant Count := Count_Of (W.Col_Alive);
      RM : constant Count := Count_Of (W.Row_Alive);
      --  New index of each live column and row; 0 for the dead.
      Old_To_New : Count_Array (1 .. P.N) := [others => 0];
      Row_Of     : Count_Array (1 .. P.M) := [others => 0];
      Total : Count := 0;
   begin
      declare
         J : Count := 0;
      begin
         for Old in 1 .. P.N loop
            pragma Loop_Invariant (J <= Old - 1);
            pragma Loop_Invariant (for all K in 1 .. P.N => Old_To_New (K) <= Old);
            if W.Col_Alive (Old) then
               J := J + 1;
               Old_To_New (Old) := J;
            end if;
         end loop;
      end;
      declare
         I : Count := 0;
      begin
         for Old in 1 .. P.M loop
            pragma Loop_Invariant (I <= Old - 1);
            pragma Loop_Invariant (for all K in 1 .. P.M => Row_Of (K) <= Old);
            if W.Row_Alive (Old) then
               I := I + 1;
               Row_Of (Old) := I;
            end if;
         end loop;
      end;
      --  Count the live entries of the live rows.
      for R in 1 .. P.M loop
         pragma Loop_Invariant (Total <= P.A.Row_Ptr (R - 1));
         if W.Row_Alive (R) then
            for K in P.A.Row_Ptr (R - 1) + 1 .. P.A.Row_Ptr (R) loop
               pragma Loop_Invariant (Total <= K - 1);
               if W.Col_Alive (P.A.Col_Idx (K)) then
                  Total := Total + 1;
               end if;
            end loop;
         end if;
      end loop;
      --  Every map entry is at most the count of live columns or rows; checked, as the
      --  counting is not proved to agree with Count_Of.
      if (for some K in 1 .. P.N => W.Col_Alive (K) and then Old_To_New (K) not in 1 .. RN)
        or else (for some K in 1 .. P.M => W.Row_Alive (K) and then Row_Of (K) not in 1 .. RM)
      then
         return R : Presolve_Result (P.N, P.M, 0, 0, 0, 0) do
            R.Ok := False;
            R.Reduced := (N => 0, M => 0, Nnz => 0, Objective => [], Offset => 0.0,
                          A => (Rows => 0, Cols => 0, Nnz => 0, Row_Ptr => [0 => 0],
                                Col_Idx => [], Values => []),
                          Rhs => [], Num_Eq => 0, Lower => [], Upper => []);
            R.Statistics := W.Statistics;
            R.Log := [];
            R.Column_Map := [];
            R.Row_Map := [];
         end return;
      end if;
      return Assemble_With (P, Lower, Upper, W, RN, RM, Old_To_New, Row_Of, Total);
   end Assemble;

   function Presolve (P : LP; Max_Passes : Natural := 20) return Presolve_Result is
      T : constant Matrix := Transpose (P.A);
      W : Work (P.N, P.M, P.N + P.M);
      Lower : Ext_Array (1 .. P.N) := P.Lower;
      Upper : Ext_Array (1 .. P.N) := P.Upper;
      Pass : Natural := 0;
      Changed : Boolean := True;
   begin
      if not Valid (T) then
         W.Ok := False;
      else
         while Changed and then Pass < Max_Passes and then not W.Infeasible and then W.Ok loop
            pragma Loop_Invariant (Fits (P, T, Lower, Upper, W));
            pragma Loop_Variant (Increases => Pass);
            Changed := False;
            Pass := Pass + 1;
            Fix_Columns (P, T, Lower, Upper, W, Changed);
            Reduce_Rows (P, T, Lower, Upper, W, Changed);
            Empty_Columns (P, T, Lower, Upper, W, Changed);
         end loop;
      end if;

      if W.Infeasible or else not W.Ok then
         return R : Presolve_Result (P.N, P.M, 0, 0, 0, 0) do
            R.Ok := W.Ok;
            R.Proven_Infeasible := W.Infeasible;
            R.Reduced := (N => 0, M => 0, Nnz => 0, Objective => [], Offset => 0.0,
                          A => (Rows => 0, Cols => 0, Nnz => 0, Row_Ptr => [0 => 0],
                                Col_Idx => [], Values => []),
                          Rhs => [], Num_Eq => 0, Lower => [], Upper => []);
            R.Statistics := W.Statistics;
            R.Log := [];
            R.Column_Map := [];
            R.Row_Map := [];
            R.Unbounded_If_Feasible := False;
         end return;
      end if;
      return Assemble (P, Lower, Upper, W);
   end Presolve;

   procedure Restore
     (P : LP; R : Presolve_Result; Reduced : Solution; S : out Solution)
   is
      N : constant Count := P.N;
      M : constant Count := P.M;
      Primal   : Real_Array (1 .. N) := [others => 0.0];
      Dual     : Real_Array (1 .. M) := [others => 0.0];
      Reduced0 : Real_Array (1 .. N) := [others => 0.0];
      T : constant Matrix := Transpose (P.A);
      Ok : Boolean := True;
      Eval_Ok : Boolean;
      Restored_Kkt : Kkt.Kkt_Error;
      --  A Primal_Infeasible dual is a ray, a proof that no point satisfies the rows and the
      --  bounds, and it has to stay one against the original. The reduced proof leans on the
      --  bounds of the reduced problem, some of which presolve made out of singleton rows; the
      --  original has those rows and not those bounds. So a singleton row is priced from the
      --  ray alone -- -K_j'y, no cost in it -- and against the bound the reduced proof used
      --  for its column, not from the reduced cost and the point, which mean nothing here.
      Ray : constant Boolean := Reduced.Status = Primal_Infeasible;
      --  For each column, the bounds it had in the problem the reduced solve saw: the reduced
      --  problem's for a column that survived, and on both sides the value of one that was
      --  removed.
      Below : Ext_Array (1 .. N) := P.Lower;
      Above : Ext_Array (1 .. N) := P.Upper;
      --  The reduced problem has an optimum and presolve removed an improving direction.
      Runs_Away : constant Boolean := R.Unbounded_If_Feasible and then Reduced.Status = Optimal;
   begin
      S := (N => N, M => M, others => <>);
      S.Iterations := Reduced.Iterations;
      if not Valid (T) then
         return;
      end if;
      for J in 1 .. R.RN loop
         Primal (R.Column_Map (J)) := Reduced.Primal (J);
         Reduced0 (R.Column_Map (J)) := Reduced.Reduced_Costs (J);
      end loop;
      for I in 1 .. R.RM loop
         Dual (R.Row_Map (I)) := Reduced.Dual (I);
      end loop;
      for J in 1 .. R.RN loop
         Below (R.Column_Map (J)) := R.Reduced.Lower (J);
         Above (R.Column_Map (J)) := R.Reduced.Upper (J);
      end loop;
      for K in 1 .. R.U loop
         if R.Log (K).Kind in Fixed_Column | Empty_Column then
            Below (R.Log (K).Index) := Fin (R.Log (K).Value);
            Above (R.Log (K).Index) := Fin (R.Log (K).Value);
         end if;
      end loop;

      for K in reverse 1 .. R.U loop
         declare
            U : constant Undo := R.Log (K);
         begin
            case U.Kind is
               when Fixed_Column =>
                  --  c_j - K_j'y over the rows whose duals are restored so far; rows still to
                  --  come in the log hold zero and contribute nothing yet. Now, not after the
                  --  loop: the singleton rows that pinned this column come next and price
                  --  themselves from it.
                  Primal (U.Index) := U.Value;
                  declare
                     Rc : Real := P.Objective (U.Index);
                  begin
                     for Q in T.Row_Ptr (U.Index - 1) + 1 .. T.Row_Ptr (U.Index) loop
                        Add (Rc, -(T.Values (Q) * Dual (T.Col_Idx (Q))), Ok);
                     end loop;
                     Reduced0 (U.Index) := Rc;
                  end;
               when Empty_Column =>
                  Primal (U.Index) := U.Value;
                  Reduced0 (U.Index) := U.Reduced_Cost;
               when Empty_Row =>
                  Dual (U.Index) := 0.0;
               when Singleton_Row =>
                  declare
                     --  Priced only when it is the bound that holds the column's cost, and only
                     --  with a price in the cone: a >= row cannot pull. Not by how near the
                     --  point is to the bound, which is only as near as the solve's tolerance:
                     --  at 1.0e-7 that dropped the dual of a binding row (#80).
                     Rc : Real := Reduced0 (U.Column);
                     Coefficient : constant Real := U.Coefficient;
                     Held : Ext;
                     Price : Real := 0.0;
                     On_Bound, In_Cone, Dominated : Boolean;
                  begin
                     if Ray then
                        Rc := 0.0;
                        for Q in T.Row_Ptr (U.Column - 1) + 1 .. T.Row_Ptr (U.Column) loop
                           Add (Rc, -(T.Values (Q) * Dual (T.Col_Idx (Q))), Ok);
                        end loop;
                     end if;
                     --  A positive reduced cost is charged to the lower bound, a negative one
                     --  to the upper, as Kkt.Evaluate and Certificates.Primal_Infeasibility do.
                     Held := (if Rc > 0.0 then Below (U.Column) else Above (U.Column));
                     --  An infinite bound is no bound to be on.
                     On_Bound := Held.Kind = Finite
                       and then abs (Held.V - U.Bound) <= 1.0e-7 * Max (1.0, abs U.Bound);
                     if Coefficient /= 0.0 then
                        if abs Coefficient >= Tiny then
                           Store (Price, Quotient (Rc, Coefficient), Ok);
                        else
                           Ok := False;
                        end if;
                     end if;
                     In_Cone := U.Index <= P.Num_Eq or else Price >= 0.0;
                     --  A >= row whose bound was beaten, by the column's own or by another
                     --  row's, never held the column: pricing
                     --  it would put the dual on a right-hand side other than the binding one.
                     Dominated := U.Index > P.Num_Eq
                       and then (if Coefficient > 0.0
                                 then Below (U.Column).Kind = Finite
                                      and then U.Bound < Below (U.Column).V
                                 else Above (U.Column).Kind = Finite
                                      and then U.Bound > Above (U.Column).V);
                     if On_Bound and then not Dominated and then Coefficient /= 0.0
                       and then Rc /= 0.0 and then In_Cone
                     then
                        Dual (U.Index) := Price;
                        --  The cost moves to the row rather than being counted twice. (Read
                        --  from the column, not Rc: for a ray Rc has no cost in it.)
                        Store (Reduced0 (U.Column), Reduced0 (U.Column) - Coefficient * Price,
                               Ok);
                     else
                        Dual (U.Index) := 0.0;
                     end if;
                  end;
            end case;
         end;
      end loop;

      --  A Dual_Infeasible result carries its certificate in Primal: the direction, not the
      --  restored feasible point.
      if Runs_Away or else Reduced.Status = Dual_Infeasible then
         if Runs_Away then
            --  The direction is all in the columns removed as unbounded.
            Primal := [others => 0.0];
         else
            --  The reduced solve found a direction of its own, and the kept columns hold it.
            --  A removed column was fixed or sat at a finite bound: it does not move along
            --  any direction, and its value, which the loop above wrote, is not part of one.
            for K in 1 .. R.U loop
               if R.Log (K).Kind in Fixed_Column | Empty_Column then
                  Primal (R.Log (K).Index) := 0.0;
               end if;
            end loop;
         end if;
         --  Either way the columns removed as unbounded improve the objective too, and are in
         --  no row the direction could break.
         for K in 1 .. R.U loop
            if R.Log (K).Kind = Empty_Column and then R.Log (K).Direction /= 0.0 then
               Primal (R.Log (K).Index) := R.Log (K).Direction;
            end if;
         end loop;
      end if;

      Kkt.Evaluate (P, Primal, Dual, Restored_Kkt, Eval_Ok);
      declare
         Objective : Real;
         Obj_Ok : Boolean;
      begin
         Primal_Objective (P, Primal, Objective, Obj_Ok);
         --  Ok is about the restored duals. The objective and the KKT error are asked for only
         --  where the status is about them, which is Optimal: a ray that proves
         --  Primal_Infeasible, or a direction that proves Dual_Infeasible, proves it whatever
         --  they are, and a solve that stopped short claims nothing.
         S.Status :=
           (if not Ok then Numerical_Error
            elsif Ray then Primal_Infeasible
            elsif Runs_Away or else Reduced.Status = Dual_Infeasible then Dual_Infeasible
            elsif Reduced.Status = Optimal and then not (Eval_Ok and then Obj_Ok)
            then Numerical_Error
            else Reduced.Status);
         S.Objective_Value := Objective;
      end;
      S.Dual_Objective_Value := Restored_Kkt.Dual_Objective;
      S.Kkt := Restored_Kkt;
      S.Primal := Primal;
      S.Dual := Dual;
      S.Reduced_Costs := Reduced0;
      S.Iterations := Reduced.Iterations;
      S.Restarts := Reduced.Restarts;
      --  Unset: the step size and primal weight the reduced solve ended on are in the reduced
      --  problem's scaling, and belong to no solve of the original.
      S.Final_Step_Size := 0.0;
      S.Final_Primal_Weight := 0.0;
   end Restore;

   procedure Solve
     (P : LP; R : Presolve_Result; Params : Pdhg_Params; S : out Solution)
   is
      Reduced_Solution : Solution (R.RN, R.RM);
      First : Solution (P.N, P.M);
   begin
      Pdhg.Solve (R.Reduced, Params, Reduced_Solution);
      Restore (P, R, Reduced_Solution, First);
      if First.Status /= Iteration_Limit then
         S := First;
         return;
      end if;
      declare
         Second : Solution (P.N, P.M);
      begin
         Pdhg.Solve (P, Params, Second);
         S := (if Is_Conclusive (Second.Status) then Second else First);
         --  Both counts are at most Max_Iteration_Limit, so the sum fits.
         S.Iterations := First.Iterations + Second.Iterations;
      end;
   end Solve;

end Prima.Presolve;
