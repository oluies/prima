--  The SPARK port against what the Scala implementation exported to ../../fixtures/lp, the
--  checks rust/prima-core/tests/conformance.rs makes of the core:
--
--  - every fixture is a consistent problem, and rebuilding its matrix through From_Triplets
--    from reversed triplets gives it back;
--  - PDHG at 1e-9 takes Scala's path (status, iterations, restarts) and, for an optimum,
--    reaches Scala's answer bit for bit (objective, primal, dual, reduced costs);
--  - for a solve that ends PrimalInfeasible or DualInfeasible, the vector the status was
--    declared on (the dual, the primal) is the fixture's certificate bit for bit;
--  - the KKT evaluation of Scala's optimal vectors reproduces Scala's (to 1e-12, as the Rust
--    suite checks; bit-for-bit agreement is counted and reported too);
--  - presolve reduces as Scala does (statistics, flags, the reduced problem bit for bit);
--  - presolve, solve, restore takes Scala's path and answer;
--  - presolve's Solve, with the fallback to the original, gives Scala's verdict and path.
--
--  Then the regressions of rust/prima-core/tests/regressions.rs that apply to this port, which
--  need no fixture: a restored Dual_Infeasible carries a recession direction, duplicate entries
--  whose sum leaves the range of Real are rejected, row pointers that stop short of the
--  entries are not a valid problem, presolve folds nothing whose result is not a Real, a
--  restored ray (of either kind) is a ray against the original, a column removed as unbounded
--  is restored inside its bounds, and a restored solution carries no step size.
--
--  The halpern, halpern_float32, float32 and mixed sections of the fixtures are skipped: the
--  Halpern method, single-precision kernels and mixed-precision solves are not ported.
--
--  Usage: conformance [fixtures/lp directory]

with Ada.Command_Line;
with Ada.Containers.Indefinite_Ordered_Sets;
with Ada.Directories;
with Ada.Strings.Fixed;
with Ada.Text_IO; use Ada.Text_IO;
with Interfaces; use Interfaces;

with Fixtures; use Fixtures;
with GNATCOLL.JSON; use GNATCOLL.JSON;
with Prima; use Prima;
with Prima.Bits;
with Prima.Certificates;
with Prima.Kkt;
with Prima.Pdhg; use Prima.Pdhg;
with Prima.Presolve;
with Prima.Problems; use Prima.Problems;
with Prima.Sparse; use Prima.Sparse;

procedure Conformance is

   package Name_Sets is new Ada.Containers.Indefinite_Ordered_Sets (String);

   Failures : Natural := 0;
   Checks   : Natural := 0;

   --  Counts per section, for the summary.
   type Section is
     (Consistent, Pdhg_Path, Pdhg_Answer, Certificate, Kkt_Section, Presolve_Section,
      Restored_Section, Solved_Section);
   Passed  : array (Section) of Natural := [others => 0];
   Tried   : array (Section) of Natural := [others => 0];
   Kkt_Bit_Exact, Kkt_Fields : Natural := 0;
   Fell_Back : Natural := 0;
   Regressions_Passed, Regressions_Tried : Natural := 0;

   --  The scala solves that carry a certificate today: infeasible,
   --  presolve-hides-infeasibility, presolve-slows-infeasibility and unbounded.
   Minimum_Certificates : constant := 4;

   procedure Fail (Name, What : String) is
   begin
      Failures := Failures + 1;
      Put_Line ("FAIL " & Name & ": " & What);
   end Fail;

   procedure Check (Ok : Boolean; Name, What : String) is
   begin
      Checks := Checks + 1;
      if not Ok then
         Fail (Name, What);
      end if;
   end Check;

   function Img (X : Long_Float) return String is (Long_Float'Image (X));
   function Img (X : Long_Integer) return String is
     (Ada.Strings.Fixed.Trim (Long_Integer'Image (X), Ada.Strings.Left));
   function Img (X : Natural) return String is
     (Ada.Strings.Fixed.Trim (Natural'Image (X), Ada.Strings.Left));

   function Same_Bits (A, B : Long_Float) return Boolean is
     (Prima.Bits.To_Bits (A) = Prima.Bits.To_Bits (B));

   procedure Check_Bits (Name, Field : String; Got, Want : Real_Array; Ok : in out Boolean) is
   begin
      if Got'Length /= Want'Length then
         Fail (Name, Field & ": length" & Got'Length'Image & " against" & Want'Length'Image);
         Ok := False;
         return;
      end if;
      for I in Got'Range loop
         if not Same_Bits (Got (I), Want (I - Got'First + Want'First)) then
            Fail (Name, Field & "(" & Img (I) & "): ada" & Img (Got (I)) & " scala"
                  & Img (Want (I - Got'First + Want'First)));
            Ok := False;
            return;
         end if;
      end loop;
   end Check_Bits;

   procedure Check_Ext_Bits (Name, Field : String; Got, Want : Ext_Array; Ok : in out Boolean)
   is
   begin
      if Got'Length /= Want'Length then
         Fail (Name, Field & ": length");
         Ok := False;
         return;
      end if;
      for I in Got'Range loop
         declare
            G : constant Ext := Got (I);
            W : constant Ext := Want (I - Got'First + Want'First);
         begin
            if G.Kind /= W.Kind or else (G.Kind = Finite and then not Same_Bits (G.V, W.V))
            then
               Fail (Name, Field & "(" & Img (I) & ") differs");
               Ok := False;
               return;
            end if;
         end;
      end loop;
   end Check_Ext_Bits;

   function Close (A, B, Rel : Long_Float) return Boolean is
     (abs (A - B) <= Rel * Long_Float'Max (Long_Float'Max (abs A, abs B), 1.0));

   --  The parameters FixtureExport solved with.
   Fixture_Params : constant Pdhg_Params :=
     (Eps_Abs => 1.0e-9, Eps_Rel => 1.0e-9, Max_Iterations => 200_000, others => <>);

   procedure Consistency (Name : String; P : LP) is
      Ok : Boolean := Valid (P);
   begin
      Tried (Consistent) := Tried (Consistent) + 1;
      Check (Ok, Name, "not a valid problem");
      if Ok then
         --  Rebuilt through From_Triplets from reversed triplets, the matrix comes back
         --  identical: sorted rows, no duplicates, no explicit zeros.
         declare
            TR, TC : Pos_Array (1 .. P.Nnz);
            TV : Real_Array (1 .. P.Nnz);
            K2 : Natural := P.Nnz;
         begin
            for R in 1 .. P.M loop
               for K in P.A.Row_Ptr (R - 1) + 1 .. P.A.Row_Ptr (R) loop
                  TR (K2) := R;
                  TC (K2) := P.A.Col_Idx (K);
                  TV (K2) := P.A.Values (K);
                  K2 := K2 - 1;
               end loop;
            end loop;
            declare
               B : constant Matrix := From_Triplets (P.M, P.N, TR, TC, TV);
            begin
               Ok := Valid (B) and then B.Nnz = P.Nnz and then B.Row_Ptr = P.A.Row_Ptr
                 and then B.Col_Idx = P.A.Col_Idx;
               if Ok then
                  Check_Bits (Name, "rebuilt values", B.Values, P.A.Values, Ok);
               end if;
               Check (Ok, Name, "From_Triplets does not rebuild the matrix");
            end;
         end;
         for J in 1 .. P.N loop
            if P.Lower (J).Kind = Finite and then P.Upper (J).Kind = Finite
              and then P.Lower (J).V > P.Upper (J).V
            then
               Ok := False;
               Fail (Name, "column" & J'Image & " has an empty box");
            end if;
         end loop;
      end if;
      if Ok then
         Passed (Consistent) := Passed (Consistent) + 1;
      end if;
   end Consistency;

   procedure Pdhg_Check (Name : String; P : LP; D : JV) is
      Want : constant JV := F (D, "scala");
      S : Solution (P.N, P.M);
      Ok : Boolean := True;
   begin
      Solve (P, Fixture_Params, S);
      Tried (Pdhg_Path) := Tried (Pdhg_Path) + 1;
      if Status_Name (S.Status) = Str (F (Want, "status"))
        and then Long_Integer (S.Iterations) = Int (F (Want, "iterations"))
        and then Long_Integer (S.Restarts) = Int (F (Want, "restarts"))
      then
         Passed (Pdhg_Path) := Passed (Pdhg_Path) + 1;
      else
         Fail (Name, "pdhg: ada " & Status_Name (S.Status) & " " & Img (S.Iterations) & "/"
               & Img (S.Restarts) & ", scala " & Str (F (Want, "status")) & " "
               & Img (Int (F (Want, "iterations"))) & "/"
               & Img (Int (F (Want, "restarts"))));
         Ok := False;
      end if;
      Checks := Checks + 1;
      if Has_Field (Want, "objective") then
         Tried (Pdhg_Answer) := Tried (Pdhg_Answer) + 1;
         if not Same_Bits (S.Objective_Value, Num (F (Want, "objective"))) then
            Fail (Name, "pdhg objective: ada" & Img (S.Objective_Value) & " scala"
                  & Img (Num (F (Want, "objective"))));
            Ok := False;
         end if;
         Check_Bits (Name, "pdhg primal", S.Primal, Floats (F (Want, "primal")), Ok);
         Check_Bits (Name, "pdhg dual", S.Dual, Floats (F (Want, "dual")), Ok);
         Check_Bits (Name, "pdhg reduced_costs", S.Reduced_Costs,
                     Floats (F (Want, "reduced_costs")), Ok);
         if Has_Field (D, "expected") and then Has_Field (F (D, "expected"), "objective") then
            if not Close (S.Objective_Value, Num (F (F (D, "expected"), "objective")), 1.0e-7)
            then
               Fail (Name, "pdhg objective far from the hand-derived optimum");
               Ok := False;
            end if;
         end if;
         if Ok then
            Passed (Pdhg_Answer) := Passed (Pdhg_Answer) + 1;
         end if;
      end if;
      --  The vector a certificate status was declared on, bit for bit: the dual for
      --  PrimalInfeasible, the primal for DualInfeasible. The exporter writes certificate for
      --  exactly these two statuses, so one missing here, or present beside another status,
      --  fails.
      declare
         Status : constant String := Str (F (Want, "status"));
         Cert_Ok : Boolean := True;
      begin
         if Status = "PrimalInfeasible" or else Status = "DualInfeasible" then
            Tried (Certificate) := Tried (Certificate) + 1;
            Checks := Checks + 1;
            if not Has_Field (Want, "certificate") then
               Fail (Name, "pdhg: " & Status & " without a certificate in the fixture");
            else
               if Status = "PrimalInfeasible" then
                  Check_Bits (Name, "pdhg certificate (dual)", S.Dual,
                              Floats (F (Want, "certificate")), Cert_Ok);
               else
                  Check_Bits (Name, "pdhg certificate (primal)", S.Primal,
                              Floats (F (Want, "certificate")), Cert_Ok);
               end if;
               if Cert_Ok then
                  Passed (Certificate) := Passed (Certificate) + 1;
               end if;
            end if;
         else
            Check (not Has_Field (Want, "certificate"), Name,
                   "pdhg: a certificate beside status " & Status);
         end if;
      end;
   end Pdhg_Check;

   procedure Kkt_Check (Name : String; P : LP; D : JV) is
      Want : constant JV := F (D, "scala");
   begin
      if Str (F (Want, "status")) /= String'("Optimal") then
         return;
      end if;
      Tried (Kkt_Section) := Tried (Kkt_Section) + 1;
      declare
         E : Prima.Kkt.Kkt_Error;
         Eval_Ok : Boolean;
         K : constant JV := F (Want, "kkt");
         Ok : Boolean := True;
         procedure Field (Key : String; Got : Long_Float) is
            W : constant Long_Float := Num (Get (K, Key));
         begin
            Kkt_Fields := Kkt_Fields + 1;
            if Same_Bits (Got, W) then
               Kkt_Bit_Exact := Kkt_Bit_Exact + 1;
            end if;
            --  The residual norms are sums of squares of tiny numbers, so they are compared
            --  with an absolute floor as well, as the Rust suite does.
            if abs (Got - W) > 1.0e-12 * Long_Float'Max (abs W, 1.0) then
               Fail (Name, "kkt " & Key & ": ada" & Img (Got) & " scala" & Img (W));
               Ok := False;
            end if;
         end Field;
      begin
         Prima.Kkt.Evaluate (P, Floats (F (Want, "primal")), Floats (F (Want, "dual")),
                             E, Eval_Ok);
         Check (Eval_Ok, Name, "kkt evaluation reported a numerical error");
         Field ("primal_residual_norm", E.Primal_Residual_Norm);
         Field ("dual_residual_norm", E.Dual_Residual_Norm);
         Field ("primal_objective", E.Primal_Objective);
         Field ("dual_objective", E.Dual_Objective);
         if Ok and then Eval_Ok then
            Passed (Kkt_Section) := Passed (Kkt_Section) + 1;
         end if;
      end;
   end Kkt_Check;

   procedure Presolve_Check (Name : String; P : LP; D : JV) is
      Pre : constant JV := F (D, "presolve");
      R : constant Prima.Presolve.Presolve_Result := Prima.Presolve.Presolve (P);
      St : constant JV := F (Pre, "stats");
      Ok : Boolean := True;
   begin
      Tried (Presolve_Section) := Tried (Presolve_Section) + 1;
      if not R.Ok then
         Fail (Name, "presolve reported a numerical error");
         return;
      end if;
      if Long_Integer (R.Statistics.Fixed_Columns) /= Int (F (St, "fixed_columns"))
        or else Long_Integer (R.Statistics.Empty_Columns) /= Int (F (St, "empty_columns"))
        or else Long_Integer (R.Statistics.Empty_Rows) /= Int (F (St, "empty_rows"))
        or else Long_Integer (R.Statistics.Singleton_Rows) /= Int (F (St, "singleton_rows"))
        or else R.Proven_Infeasible /= Bool ((F (Pre, "proven_infeasible")))
        or else R.Unbounded_If_Feasible /= Bool ((F (Pre, "unbounded_if_feasible")))
      then
         Fail (Name, "presolve statistics or flags differ");
         Ok := False;
      end if;
      if Ok and then not R.Proven_Infeasible then
         declare
            W : constant LP := Load (F (Pre, "reduced"));
            G : LP renames R.Reduced;
         begin
            if G.N /= W.N or else G.M /= W.M or else G.Nnz /= W.Nnz
              or else G.Num_Eq /= W.Num_Eq or else G.A.Row_Ptr /= W.A.Row_Ptr
              or else G.A.Col_Idx /= W.A.Col_Idx
            then
               Fail (Name, "reduced problem structure differs");
               Ok := False;
            else
               Check_Bits (Name, "reduced.objective", G.Objective, W.Objective, Ok);
               Check_Bits (Name, "reduced.objective_offset", [1 => G.Offset], [1 => W.Offset],
                           Ok);
               Check_Bits (Name, "reduced.rhs", G.Rhs, W.Rhs, Ok);
               Check_Ext_Bits (Name, "reduced.lower", G.Lower, W.Lower, Ok);
               Check_Ext_Bits (Name, "reduced.upper", G.Upper, W.Upper, Ok);
               Check_Bits (Name, "reduced.values", G.A.Values, W.A.Values, Ok);
            end if;
         end;
      end if;
      Checks := Checks + 1;
      if Ok then
         Passed (Presolve_Section) := Passed (Presolve_Section) + 1;
      end if;

      --  Presolve, solve, restore.
      if Ok and then Has_Field (Pre, "restored") and then Kind (F (Pre, "restored")) /= JSON_Null_Type
      then
         Tried (Restored_Section) := Tried (Restored_Section) + 1;
         declare
            Want : constant JV := F (Pre, "restored");
            Red  : Solution (R.RN, R.RM);
            S    : Solution (P.N, P.M);
            Ok2  : Boolean := True;
         begin
            Solve (R.Reduced, Fixture_Params, Red);
            Prima.Presolve.Restore (P, R, Red, S);
            if Status_Name (S.Status) /= Str (F (Want, "status"))
              or else Long_Integer (S.Iterations) /= Int (F (Want, "iterations"))
              or else Long_Integer (S.Restarts) /= Int (F (Want, "restarts"))
            then
               Fail (Name, "restored: ada " & Status_Name (S.Status) & " "
                     & Img (S.Iterations) & "/" & Img (S.Restarts) & ", scala "
                     & Str (F (Want, "status")) & " " & Img (Int (F (Want, "iterations")))
                     & "/" & Img (Int (F (Want, "restarts"))));
               Ok2 := False;
            elsif S.Status = Optimal then
               if not Same_Bits (S.Objective_Value, Num (F (Want, "objective"))) then
                  Fail (Name, "restored objective: ada" & Img (S.Objective_Value) & " scala"
                        & Img (Num (F (Want, "objective"))));
                  Ok2 := False;
               end if;
               Check_Bits (Name, "restored primal", S.Primal, Floats (F (Want, "primal")),
                           Ok2);
               Check_Bits (Name, "restored dual", S.Dual, Floats (F (Want, "dual")), Ok2);
               Check_Bits (Name, "restored reduced_costs", S.Reduced_Costs,
                           Floats (F (Want, "reduced_costs")), Ok2);
               declare
                  K : constant JV := F (Want, "kkt");
               begin
                  if not Close (S.Kkt.Dual_Objective, Num (F (K, "dual_objective")), 1.0e-12)
                  then
                     Fail (Name, "restored dual objective");
                     Ok2 := False;
                  end if;
                  if abs (S.Kkt.Dual_Residual_Norm - Num (F (K, "dual_residual_norm")))
                    > 1.0e-12
                  then
                     Fail (Name, "restored dual residual");
                     Ok2 := False;
                  end if;
               end;
            end if;
            Checks := Checks + 1;
            if Ok2 then
               Passed (Restored_Section) := Passed (Restored_Section) + 1;
            end if;
         end;
      end if;

      --  Presolve's own Solve, with its fallback to the original (#27).
      if Ok and then Has_Field (Pre, "solved") and then Kind (F (Pre, "solved")) /= JSON_Null_Type then
         Tried (Solved_Section) := Tried (Solved_Section) + 1;
         declare
            Want : constant JV := F (Pre, "solved");
            Params : Pdhg_Params := Fixture_Params;
            S : Solution (P.N, P.M);
            Ok2 : Boolean := True;
         begin
            Params.Max_Iterations := Nat (F (Pre, "fallback_max_iterations"));
            Prima.Presolve.Solve (P, R, Params, S);
            if Status_Name (S.Status) /= Str (F (Want, "status"))
              or else Long_Integer (S.Iterations) /= Int (F (Want, "iterations"))
              or else Long_Integer (S.Restarts) /= Int (F (Want, "restarts"))
            then
               Fail (Name, "solved: ada " & Status_Name (S.Status) & " " & Img (S.Iterations)
                     & "/" & Img (S.Restarts) & ", scala " & Str (F (Want, "status")) & " "
                     & Img (Int (F (Want, "iterations"))) & "/"
                     & Img (Int (F (Want, "restarts"))));
               Ok2 := False;
            elsif Str (F (Want, "status")) = String'("Optimal") then
               Check_Bits (Name, "solved dual", S.Dual, Floats (F (Want, "dual")), Ok2);
            end if;
            if S.Iterations > Params.Max_Iterations then
               Fell_Back := Fell_Back + 1;
            end if;
            Checks := Checks + 1;
            if Ok2 then
               Passed (Solved_Section) := Passed (Solved_Section) + 1;
            end if;
         end;
      end if;
   end Presolve_Check;

   --  One regression: counted, and a failure if it does not hold.
   procedure Regression (Holds : Boolean; Name, What : String) is
   begin
      Regressions_Tried := Regressions_Tried + 1;
      if Holds then
         Regressions_Passed := Regressions_Passed + 1;
      else
         Fail (Name, What);
      end if;
   end Regression;

   --  A column in no row whose objective runs away along it, beside u + v = 1 over u, v >= 0.
   --  Presolve removes the column, the reduced solve is Optimal, and Restore must report
   --  Dual_Infeasible with the direction in Primal (Sign on the column, zero elsewhere), not
   --  the restored feasible point. Sign +1: min -x over x >= 0. Sign -1: min x over x <= 0.
   procedure Recession_Regression (Name : String; Sign : Real) is
      Params : constant Pdhg_Params :=
        (Eps_Abs => 1.0e-9, Eps_Rel => 1.0e-9, Max_Iterations => 100_000, others => <>);
      P : constant LP :=
        (N => 3, M => 1, Nnz => 2,
         Objective => [-Sign, 0.0, 0.0],
         Offset => 0.0,
         A => (Rows => 1, Cols => 3, Nnz => 2, Row_Ptr => [0 => 0, 1 => 2],
               Col_Idx => [2, 3], Values => [1.0, 1.0]),
         Rhs => [1.0],
         Num_Eq => 1,
         Lower => [(if Sign > 0.0 then Fin (0.0) else Minus_Infinity), Fin (0.0), Fin (0.0)],
         Upper => [(if Sign > 0.0 then Plus_Infinity else Fin (0.0)), Plus_Infinity,
                   Plus_Infinity]);
      R : constant Prima.Presolve.Presolve_Result := Prima.Presolve.Presolve (P);
   begin
      Regression (R.Ok and then not R.Proven_Infeasible and then R.Unbounded_If_Feasible,
                  Name, "presolve did not flag the problem unbounded if feasible");
      if not (R.Ok and then not R.Proven_Infeasible) then
         return;
      end if;
      declare
         Red : Solution (R.RN, R.RM);
         S   : Solution (P.N, P.M);
         Kd  : Real_Array (1 .. P.M);
         Kd_Ok : Boolean;
      begin
         Solve (R.Reduced, Params, Red);
         Prima.Presolve.Restore (P, R, Red, S);
         Regression (S.Status = Dual_Infeasible, Name,
                     "restored status is " & Status_Name (S.Status));
         Regression (S.Primal = [Sign, 0.0, 0.0], Name,
                     "restored primal is (" & Img (S.Primal (1)) & "," & Img (S.Primal (2))
                     & "," & Img (S.Primal (3)) & "), not the recession direction ("
                     & Img (Sign) & ", 0, 0)");
         --  And the direction is a certificate: the recession test accepts it.
         Multiply (P.A, S.Primal, Kd, Kd_Ok);
         declare
            V : constant Prima.Certificates.Violation :=
              Prima.Certificates.Dual_Infeasibility (P, S.Primal, Kd);
         begin
            Regression (Kd_Ok and then V.Exists
                        and then V.Value <= Params.Infeasibility_Tolerance,
                        Name, "restored primal is not an unboundedness certificate");
         end;
      end;
   end Recession_Regression;

   Tight : constant Pdhg_Params :=
     (Eps_Abs => 1.0e-9, Eps_Rel => 1.0e-9, Max_Iterations => 100_000, others => <>);

   --  A problem from its entries, as Rust's LpBuilder gives one: every row is a >= row.
   function Problem
     (Objective : Real_Array; Rows, Cols : Pos_Array; Vals, Rhs : Real_Array;
      Lower, Upper : Ext_Array) return LP
   is
      A : constant Matrix := From_Triplets (Rhs'Length, Objective'Length, Rows, Cols, Vals);
   begin
      return (N => Objective'Length, M => Rhs'Length, Nnz => A.Nnz, Objective => Objective,
              Offset => 0.0, A => A, Rhs => Rhs, Num_Eq => 0, Lower => Lower, Upper => Upper);
   end Problem;

   function Total (S : Prima.Presolve.Stats) return Natural is
     (S.Fixed_Columns + S.Empty_Columns + S.Empty_Rows + S.Singleton_Rows);

   --  Presolve folds nothing into a row that would leave the row a right-hand side, or a
   --  column a bound, beyond what this port holds. Rust's test uses 1e308, whose products
   --  are infinite; here a value is at most Big, and a result beyond Big is the equivalent.
   procedure Folding_Regressions is
      Top : constant Real := Big;
   begin
      --  10 z1 - 10 z2 + x >= 0 and x + y >= 1, z1 and z2 fixed at Big: each product is
      --  beyond Big. Neither column can be folded, so both stay and nothing else follows.
      declare
         Name : constant String := "regression fixed column beyond Big";
         P : constant LP := Problem
           (Objective => [0.0, 0.0, 1.0, 1.0],
            Rows => [1, 1, 1, 2, 2], Cols => [1, 2, 3, 3, 4],
            Vals => [10.0, -10.0, 1.0, 1.0, 1.0], Rhs => [0.0, 1.0],
            Lower => [Fin (Top), Fin (Top), Fin (0.0), Fin (0.0)],
            Upper => [Fin (Top), Fin (Top), Plus_Infinity, Plus_Infinity]);
         R : constant Prima.Presolve.Presolve_Result := Prima.Presolve.Presolve (P);
      begin
         Regression (Valid (P) and then R.Ok and then not R.Proven_Infeasible, Name,
                     "presolve reported a numerical error or a verdict");
         Regression (R.Ok and then Total (R.Statistics) = 0 and then R.Reduced = P, Name,
                     "the reduced problem is not the original");
      end;
      --  A column that does fold beside one that does not: z1 at Big with coefficient 10
      --  stays, z2 at 2 goes, and the row's right-hand side takes its shift.
      declare
         Name : constant String := "regression fixed column beside one beyond Big";
         P : constant LP := Problem
           (Objective => [0.0, 0.0, 1.0],
            Rows => [1, 1, 1], Cols => [1, 2, 3], Vals => [10.0, 1.0, 1.0], Rhs => [0.0],
            Lower => [Fin (Top), Fin (2.0), Fin (0.0)],
            Upper => [Fin (Top), Fin (2.0), Plus_Infinity]);
         R : constant Prima.Presolve.Presolve_Result := Prima.Presolve.Presolve (P);
      begin
         Regression (R.Ok and then not R.Proven_Infeasible
                     and then R.Statistics.Fixed_Columns = 1 and then Total (R.Statistics) = 1
                     and then R.RN = 2 and then R.RM = 1 and then R.Reduced.Rhs (1) = -2.0,
                     Name, "the foldable column was not folded alone");
      end;
      --  1e-300 x >= 1e10 with x >= 0: the bound it implies, 1e310, is not a double. And
      --  1e-100 x >= 1e100: 1e200 is a double but beyond Big. Either way the row stays.
      for Case_Number in 1 .. 2 loop
         declare
            Name : constant String :=
              (if Case_Number = 1 then "regression singleton bound not finite"
               else "regression singleton bound beyond Big");
            P : constant LP := Problem
              (Objective => [1.0, 1.0],
               Rows => [1, 2, 2], Cols => [1, 1, 2],
               Vals => [(if Case_Number = 1 then 1.0e-300 else 1.0e-100), 1.0, 1.0],
               Rhs => [(if Case_Number = 1 then 1.0e10 else 1.0e100), 1.0],
               Lower => [Fin (0.0), Fin (0.0)], Upper => [Plus_Infinity, Plus_Infinity]);
            R : constant Prima.Presolve.Presolve_Result := Prima.Presolve.Presolve (P);
         begin
            Regression (Valid (P) and then R.Ok and then not R.Proven_Infeasible, Name,
                        "presolve reported a numerical error or a verdict");
            Regression (R.Ok and then R.Statistics.Singleton_Rows = 0 and then R.Reduced = P,
                        Name, "the reduced problem is not the original");
         end;
      end loop;
   end Folding_Regressions;

   --  min -x - y with x - y + z >= 0, x, y >= 0 and z fixed at 5: the reduced solve itself
   --  ends Dual_Infeasible, and z's value has no place in the direction.
   procedure Reduced_Ray_Regression is
      Name : constant String := "regression ray from a reduced ray";
      Params : constant Pdhg_Params := (others => <>);
      P : constant LP := Problem
        (Objective => [-1.0, -1.0, 0.0],
         Rows => [1, 1, 1], Cols => [1, 2, 3], Vals => [1.0, -1.0, 1.0], Rhs => [0.0],
         Lower => [Fin (0.0), Fin (0.0), Fin (5.0)],
         Upper => [Plus_Infinity, Plus_Infinity, Fin (5.0)]);
      R : constant Prima.Presolve.Presolve_Result := Prima.Presolve.Presolve (P);
   begin
      Regression (R.Ok and then not R.Proven_Infeasible and then R.RN = 2, Name,
                  "presolve did not leave the two free columns");
      if not (R.Ok and then not R.Proven_Infeasible) then
         return;
      end if;
      declare
         Red : Solution (R.RN, R.RM);
         S   : Solution (P.N, P.M);
         Kd  : Real_Array (1 .. P.M);
         Kd_Ok : Boolean;
      begin
         Solve (R.Reduced, Params, Red);
         Regression (Red.Status = Dual_Infeasible, Name,
                     "reduced status is " & Status_Name (Red.Status));
         Prima.Presolve.Restore (P, R, Red, S);
         Regression (S.Status = Dual_Infeasible, Name,
                     "restored status is " & Status_Name (S.Status));
         Regression (S.Primal (3) = 0.0, Name,
                     "the fixed column has" & Img (S.Primal (3)) & " in the direction, not 0");
         Multiply (P.A, S.Primal, Kd, Kd_Ok);
         declare
            V : constant Prima.Certificates.Violation :=
              Prima.Certificates.Dual_Infeasibility (P, S.Primal, Kd);
         begin
            Regression (Kd_Ok and then V.Exists
                        and then V.Value <= Params.Infeasibility_Tolerance,
                        Name, "restored primal is not an unboundedness certificate");
         end;
      end;
   end Reduced_Ray_Regression;

   --  x free, y >= 0, x >= 1 and -x - y >= 0. Presolve folds x >= 1 into x's lower bound, and
   --  the reduced proof leans on that bound; the original's has to put the weight on the row.
   procedure Farkas_Regression is
      Name : constant String := "regression singleton row in a Farkas ray";
      Params : constant Pdhg_Params := (others => <>);
      P : constant LP := Problem
        (Objective => [1.0, 1.0],
         Rows => [1, 2, 2], Cols => [1, 1, 2], Vals => [1.0, -1.0, -1.0], Rhs => [1.0, 0.0],
         Lower => [Minus_Infinity, Fin (0.0)], Upper => [Plus_Infinity, Plus_Infinity]);
      R : constant Prima.Presolve.Presolve_Result := Prima.Presolve.Presolve (P);
   begin
      Regression (R.Ok and then not R.Proven_Infeasible
                  and then R.Statistics.Singleton_Rows = 1 and then R.RM = 1, Name,
                  "presolve did not fold the one singleton row");
      if not (R.Ok and then not R.Proven_Infeasible and then R.RM = 1) then
         return;
      end if;
      declare
         Red : Solution (R.RN, R.RM);
         S   : Solution (P.N, P.M);
         T   : constant Matrix := Transpose (P.A);
         Aty : Real_Array (1 .. P.N);
         Aty_Ok : Boolean;
      begin
         Solve (R.Reduced, Params, Red);
         Regression (Red.Status = Primal_Infeasible, Name,
                     "reduced status is " & Status_Name (Red.Status));
         Prima.Presolve.Restore (P, R, Red, S);
         Regression (S.Status = Primal_Infeasible, Name,
                     "restored status is " & Status_Name (S.Status));
         --  The row takes exactly what its column's bound carried in the reduced proof.
         Regression (Same_Bits (S.Dual (1), Red.Dual (1))
                     and then Same_Bits (S.Dual (2), Red.Dual (1)), Name,
                     "restored dual is (" & Img (S.Dual (1)) & "," & Img (S.Dual (2))
                     & "), not" & Img (Red.Dual (1)) & " twice");
         Multiply (T, S.Dual, Aty, Aty_Ok);
         declare
            V : constant Prima.Certificates.Violation :=
              Prima.Certificates.Primal_Infeasibility (P, S.Dual, Aty);
         begin
            Regression (Valid (T) and then Aty_Ok and then V.Exists
                        and then V.Value <= Params.Infeasibility_Tolerance,
                        Name, "restored dual is not an infeasibility certificate");
         end;
      end;
   end Farkas_Regression;

   --  A column removed as unbounded is restored inside its bounds.
   procedure Clamp_Regressions is
      Short : constant Pdhg_Params := (Max_Iterations => 3, others => <>);
   begin
      --  min -x + u + v with x in [3, inf) in no row, and u + 2v >= 2 over u, v >= 0. Three
      --  iterations do not finish, and the point returned has x at 3, not at 0.
      declare
         Name : constant String := "regression unbounded column above a lower bound";
         P : constant LP := Problem
           (Objective => [-1.0, 1.0, 1.0],
            Rows => [1, 1], Cols => [2, 3], Vals => [1.0, 2.0], Rhs => [2.0],
            Lower => [Fin (3.0), Fin (0.0), Fin (0.0)],
            Upper => [Plus_Infinity, Plus_Infinity, Plus_Infinity]);
         R : constant Prima.Presolve.Presolve_Result := Prima.Presolve.Presolve (P);
      begin
         Regression (R.Ok and then not R.Proven_Infeasible and then R.Unbounded_If_Feasible,
                     Name, "presolve did not flag the problem unbounded if feasible");
         if R.Ok and then not R.Proven_Infeasible then
            declare
               Red : Solution (R.RN, R.RM);
               S   : Solution (P.N, P.M);
            begin
               Solve (R.Reduced, Short, Red);
               Prima.Presolve.Restore (P, R, Red, S);
               Regression (S.Status = Iteration_Limit, Name,
                           "restored status is " & Status_Name (S.Status));
               Regression (S.Primal (1) = 3.0, Name,
                           "the column is restored at" & Img (S.Primal (1)) & ", not 3");
            end;
         end if;
      end;
      --  The same with the infinite side below: x in (-inf, -3] with cost 1, beside y >= 1.
      --  Nothing is left to iterate on, so this one ends Optimal and becomes the direction.
      declare
         Name : constant String := "regression unbounded column below an upper bound";
         P : constant LP := Problem
           (Objective => [1.0, 1.0],
            Rows => [1], Cols => [2], Vals => [1.0], Rhs => [1.0],
            Lower => [Minus_Infinity, Fin (0.0)], Upper => [Fin (-3.0), Plus_Infinity]);
         R : constant Prima.Presolve.Presolve_Result := Prima.Presolve.Presolve (P);
      begin
         if R.Ok and then not R.Proven_Infeasible then
            declare
               Red : Solution (R.RN, R.RM);
               S   : Solution (P.N, P.M);
            begin
               Solve (R.Reduced, Short, Red);
               Prima.Presolve.Restore (P, R, Red, S);
               Regression (S.Status = Dual_Infeasible and then S.Primal = [-1.0, 0.0], Name,
                           "restored " & Status_Name (S.Status) & " (" & Img (S.Primal (1))
                           & "," & Img (S.Primal (2)) & "), not Dual_Infeasible (-1, 0)");
            end;
         else
            Regression (False, Name, "presolve reported a numerical error or a verdict");
         end if;
      end;
   end Clamp_Regressions;

   --  #80. X is free but for two rows, 0 <= X and X <= 1045, which presolve folds into its box.
   --  The reduced answers are written out as a solve at a loose tolerance leaves them: X near
   --  its bound and not on it, with the cost the bound holds in its reduced cost.
   procedure Priced_By_Cost_Regression
     (Cost, X, Y, Reduced_Cost : Real; Lower_Dual, Upper_Dual : Real)
   is
      Name : constant String := "regression a singleton row priced by its column's cost";
      P : constant LP := Problem
        (Objective => [Cost, 1.0],
         Rows => [1, 2, 3, 3], Cols => [1, 1, 1, 2], Vals => [1.0, -1.0, 1.0, 1.0],
         Rhs => [0.0, -1045.0, 4.0],
         Lower => [Minus_Infinity, Fin (0.0)], Upper => [Plus_Infinity, Fin (10.0)]);
      R : constant Prima.Presolve.Presolve_Result := Prima.Presolve.Presolve (P);
   begin
      if not (R.Ok and then not R.Proven_Infeasible and then R.RN = 2 and then R.RM = 1) then
         Regression (False, Name, "presolve did not fold the two singleton rows");
         return;
      end if;
      declare
         Red : Solution (R.RN, R.RM);
         S   : Solution (P.N, P.M);
      begin
         Solve (R.Reduced, Tight, Red);
         Red.Status := Optimal;
         Red.Primal := [X, Y];
         Red.Dual := [1 => 1.0];
         Red.Reduced_Costs := [Reduced_Cost, 0.0];
         Prima.Presolve.Restore (P, R, Red, S);
         Regression (S.Dual = [Lower_Dual, Upper_Dual, 1.0], Name,
                     "the rows' duals are" & Img (S.Dual (1)) & " and" & Img (S.Dual (2)));
         Regression (S.Reduced_Costs = [0.0, 0.0] and then S.Kkt.Dual_Residual_Norm = 0.0,
                     Name, "a cost was left on the column");
      end;
   end Priced_By_Cost_Regression;

   --  X >= 0 and then X >= -5.0e-8, which is slack at 0 and within the 1.0e-7 that counts as
   --  the same bound. Newest first, the slack row is seen first; with a cost of 1.0e9 on it the
   --  dual objective was -50 against a primal of 0.
   procedure Supplying_Row_Regression is
      Name : constant String := "regression two singleton rows with nearly one bound";
      P : constant LP := Problem
        (Objective => [1.0e9 + 1.0, 1.0],
         Rows => [1, 2, 3, 3], Cols => [1, 1, 1, 2], Vals => [1.0, 1.0, 1.0, 1.0],
         Rhs => [0.0, -5.0e-8, 4.0],
         Lower => [Minus_Infinity, Fin (0.0)], Upper => [Plus_Infinity, Fin (10.0)]);
      R : constant Prima.Presolve.Presolve_Result := Prima.Presolve.Presolve (P);
   begin
      if not (R.Ok and then not R.Proven_Infeasible and then R.RN = 2 and then R.RM = 1) then
         Regression (False, Name, "presolve did not fold the two singleton rows");
         return;
      end if;
      declare
         Red : Solution (R.RN, R.RM);
         S   : Solution (P.N, P.M);
      begin
         Solve (R.Reduced, Tight, Red);
         Red.Status := Optimal;
         Red.Primal := [0.0, 4.0];
         Red.Dual := [1 => 1.0];
         Red.Reduced_Costs := [1.0e9, 0.0];
         Prima.Presolve.Restore (P, R, Red, S);
         Regression (S.Dual = [1.0e9, 0.0, 1.0] and then S.Dual_Objective_Value = 4.0, Name,
                     "the rows' duals are" & Img (S.Dual (1)) & " and" & Img (S.Dual (2)));
      end;
   end Supplying_Row_Regression;

   --  x fixed at 2 leaves u + 2v >= 2 behind; the reduced solve's step size and primal weight
   --  belong to that problem's scaling, not the original's, so a restored solution has them
   --  unset (zero, as in C++; Scala and Rust use NaN, which a Real cannot hold).
   procedure Step_Size_Regression is
      Name : constant String := "regression restored step size and primal weight";
      P : constant LP := Problem
        (Objective => [1.0, 1.0, 1.0],
         Rows => [1, 1, 1], Cols => [1, 2, 3], Vals => [1.0, 1.0, 2.0], Rhs => [4.0],
         Lower => [Fin (2.0), Fin (0.0), Fin (0.0)],
         Upper => [Fin (2.0), Plus_Infinity, Plus_Infinity]);
      R : constant Prima.Presolve.Presolve_Result := Prima.Presolve.Presolve (P);
      Short : constant Pdhg_Params := (Max_Iterations => 3, others => <>);
   begin
      if not (R.Ok and then not R.Proven_Infeasible) then
         Regression (False, Name, "presolve reported a numerical error or a verdict");
         return;
      end if;
      declare
         Red : Solution (R.RN, R.RM);
         S, Solved, Capped : Solution (P.N, P.M);
      begin
         Solve (R.Reduced, Tight, Red);
         Regression (Red.Final_Step_Size > 0.0 and then Red.Final_Primal_Weight > 0.0, Name,
                     "the reduced solve ended without a step size or a primal weight");
         Prima.Presolve.Restore (P, R, Red, S);
         Regression (S.Status = Optimal and then S.Final_Step_Size = 0.0
                     and then S.Final_Primal_Weight = 0.0, Name,
                     "restored " & Status_Name (S.Status) & " with step size"
                     & Img (S.Final_Step_Size) & " and primal weight"
                     & Img (S.Final_Primal_Weight));
         --  Solve returns the restored solution, so the same holds there; and when it falls
         --  back to the original and that solve is not conclusive either, the restored point
         --  is still what comes back.
         Prima.Presolve.Solve (P, R, Tight, Solved);
         Regression (Solved.Status = Optimal and then Solved.Final_Step_Size = 0.0
                     and then Solved.Final_Primal_Weight = 0.0, Name,
                     "Solve gave " & Status_Name (Solved.Status) & " with step size"
                     & Img (Solved.Final_Step_Size));
         Prima.Presolve.Solve (P, R, Short, Capped);
         Regression (Capped.Status = Iteration_Limit and then Capped.Final_Step_Size = 0.0
                     and then Capped.Final_Primal_Weight = 0.0, Name,
                     "a limited Solve gave " & Status_Name (Capped.Status) & " with step size"
                     & Img (Capped.Final_Step_Size));
      end;
   end Step_Size_Regression;

   --  x fixed at 1e100 with cost 1e100: its share of the objective is beyond Big. Beside it
   --  u + v >= 2 at costs 1 and 2, and w in no row. Presolve used to report a numerical error
   --  for the whole problem, whatever the rest of it was.
   procedure Constant_Regressions is
      procedure Try
        (Name : String; Cost_Of_W : Real; Infeasible : Boolean; Want : Solve_Status;
         Params : Pdhg_Params := Tight)
      is
         --  The second row, -u - v >= -1, contradicts the first; or repeats it.
         Sign : constant Real := (if Infeasible then -1.0 else 1.0);
         P : constant LP := Problem
           (Objective => [1.0e100, 1.0, 2.0, Cost_Of_W],
            Rows => [1, 1, 2, 2], Cols => [2, 3, 2, 3], Vals => [1.0, 1.0, Sign, Sign],
            Rhs => [2.0, (if Infeasible then -1.0 else 2.0)],
            Lower => [Fin (1.0e100), Fin (0.0), Fin (0.0), Fin (0.0)],
            Upper => [Fin (1.0e100), Plus_Infinity, Plus_Infinity, Plus_Infinity]);
         R : constant Prima.Presolve.Presolve_Result := Prima.Presolve.Presolve (P);
         S : Solution (P.N, P.M);
      begin
         Regression (R.Ok and then not R.Proven_Infeasible, Name,
                     "presolve reported a numerical error or a verdict");
         if R.Ok and then not R.Proven_Infeasible then
            Prima.Presolve.Solve (P, R, Params, S);
            Regression (S.Status = Want, Name,
                        "Solve gave " & Status_Name (S.Status) & ", not " & Status_Name (Want));
            if Want = Dual_Infeasible then
               Regression (S.Primal = [0.0, 0.0, 0.0, 1.0], Name, "the direction is not w's");
            elsif Want = Numerical_Error then
               Regression (S.Primal (1) = 1.0e100 and then abs (S.Primal (2) - 2.0) < 1.0e-6,
                           Name, "the optimal point did not come back");
            end if;
         end if;
      end Try;
   begin
      Try ("regression constant beyond Big, unbounded", -1.0, False, Dual_Infeasible);
      Try ("regression constant beyond Big, infeasible", 1.0, True, Primal_Infeasible);
      Try ("regression constant beyond Big, feasible", 1.0, False, Numerical_Error);
      --  Stopped short, it says so: more iterations would settle what the problem is.
      Try ("regression constant beyond Big, stopped short", 1.0, True, Iteration_Limit,
           (Max_Iterations => 3, others => <>));
   end Constant_Regressions;

   procedure Regressions is
      Top : constant Real := Big;
   begin
      Recession_Regression ("regression recession upwards", 1.0);
      Recession_Regression ("regression recession downwards", -1.0);
      Constant_Regressions;

      --  Duplicate entries whose sum leaves the range of Real: rejected, not accepted with a
      --  wrong value. (Rust's test uses 1e308 twice, whose sum is infinite; here an entry is
      --  at most Big, and Big + Big is the nearest equivalent.)
      declare
         B : constant Matrix := From_Triplets (1, 1, [1, 1], [1, 1], [Top, Top]);
      begin
         Regression (not Valid (B), "regression duplicate overflow",
                     "From_Triplets accepted duplicates that sum beyond Big");
      end;
      --  The same below zero, and among other entries of a larger matrix.
      declare
         B : constant Matrix :=
           From_Triplets (2, 2, [2, 1, 2, 2], [2, 1, 1, 2], [-Top, 1.0, 2.0, -1.0e140]);
      begin
         Regression (not Valid (B), "regression duplicate overflow, negative",
                     "From_Triplets accepted duplicates that sum beyond -Big");
      end;
      --  A sum of duplicates inside the range is still merged.
      declare
         B : constant Matrix := From_Triplets (1, 1, [1, 1], [1, 1], [Top, -Top / 2.0]);
      begin
         Regression (Valid (B) and then B.Nnz = 1
                     and then Same_Bits (B.Values (1), Top - Top / 2.0),
                     "regression duplicate merge",
                     "From_Triplets did not merge duplicates with a sum in range");
      end;

      --  One row whose pointers end at 0 while one entry is supplied: that entry would be
      --  dropped. Not a valid problem, so no operation of the port accepts it.
      declare
         P : constant LP :=
           (N => 1, M => 1, Nnz => 1,
            Objective => [1.0], Offset => 0.0,
            A => (Rows => 1, Cols => 1, Nnz => 1, Row_Ptr => [0 => 0, 1 => 0],
                  Col_Idx => [1], Values => [2.0]),
            Rhs => [1.0], Num_Eq => 0,
            Lower => [Fin (0.0)], Upper => [Plus_Infinity]);
         Full : LP := P;
      begin
         Regression (not Valid (P.A) and then not Valid (P), "regression short row pointers",
                     "row pointers that stop short of the entries were accepted");
         --  With the pointer at the entry, the same problem is valid.
         Full.A.Row_Ptr (1) := 1;
         Regression (Valid (Full), "regression short row pointers",
                     "the same problem with complete row pointers was rejected");
      end;

      --  The presolve and restore faults of the next round (#45).
      Folding_Regressions;
      Reduced_Ray_Regression;
      Farkas_Regression;
      Clamp_Regressions;
      Step_Size_Regression;
      Priced_By_Cost_Regression (3.0, 3.0e-4, 3.9997, 2.0, Lower_Dual => 2.0, Upper_Dual => 0.0);
      Priced_By_Cost_Regression (-3.0, 1044.7, 0.0, -4.0, Lower_Dual => 0.0, Upper_Dual => 4.0);
      Supplying_Row_Regression;
   end Regressions;

   procedure Run_Parsed (Name : String; D : JV);

   procedure Run_Fixture (Path, Name : String) is
   begin
      Run_Parsed (Name, Read_File (Path));
   end Run_Fixture;

   procedure Run_Parsed (Name : String; D : JV) is
      P : constant LP := Load (D);
   begin
      Consistency (Name, P);
      if Valid (P) then
         Pdhg_Check (Name, P, D);
         Kkt_Check (Name, P, D);
         Presolve_Check (Name, P, D);
      end if;
   end Run_Parsed;

   Dir : constant String :=
     (if Ada.Command_Line.Argument_Count >= 1 then Ada.Command_Line.Argument (1)
      else "../../fixtures/lp");
   Names : Name_Sets.Set;
   Search : Ada.Directories.Search_Type;
   Dir_Item : Ada.Directories.Directory_Entry_Type;
begin
   Ada.Directories.Start_Search (Search, Dir, "*.json");
   while Ada.Directories.More_Entries (Search) loop
      Ada.Directories.Get_Next_Entry (Search, Dir_Item);
      Names.Insert (Ada.Directories.Simple_Name (Dir_Item));
   end loop;
   Ada.Directories.End_Search (Search);

   for Name of Names loop
      Run_Fixture (Ada.Directories.Compose (Dir, Name), Ada.Directories.Base_Name (Name));
   end loop;

   Regressions;

   --  The regressions first, so that the fixture summary keeps its place at the end.
   Put_Line ("regressions:" & Regressions_Passed'Image & " of" & Regressions_Tried'Image);
   Put_Line ("fixtures:" & Names.Length'Image);
   for S in Section loop
      Put_Line ("  " & S'Image & ":" & Passed (S)'Image & " of" & Tried (S)'Image);
   end loop;
   Put_Line ("  KKT fields bit for bit:" & Kkt_Bit_Exact'Image & " of" & Kkt_Fields'Image);
   Put_Line ("  presolve solves that fell back to the original:" & Fell_Back'Image);
   Put_Line ("  skipped: halpern, halpern_float32, float32 and mixed (the Halpern method,"
             & " single-precision kernels and mixed precision are not ported)");
   if Regressions_Tried = 0 then
      Fail ("suite", "no regression check ran");
   end if;
   if Names.Is_Empty or else Fell_Back = 0 then
      Fail ("suite", "no fixtures, or no fixture took the presolve fallback");
   end if;
   if Tried (Certificate) < Minimum_Certificates then
      Fail ("suite", "only" & Tried (Certificate)'Image & " certificates compared, fewer than"
            & Natural'Image (Minimum_Certificates));
   end if;
   if Failures > 0 then
      Put_Line ("FAILED:" & Failures'Image & " failures");
      Ada.Command_Line.Set_Exit_Status (Ada.Command_Line.Failure);
   else
      Put_Line ("PASSED");
   end if;
end Conformance;
