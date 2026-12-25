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
--  whose sum leaves the range of Real are rejected, and row pointers that stop short of the
--  entries are not a valid problem.
--
--  The float32 and mixed sections of the fixtures are skipped: single-precision kernels and
--  mixed-precision solves are not ported.
--
--  Usage: conformance [fixtures/lp directory]

with Ada.Command_Line;
with Ada.Containers.Indefinite_Ordered_Sets;
with Ada.Directories;
with Ada.Strings.Fixed;
with Ada.Text_IO; use Ada.Text_IO;
with Interfaces; use Interfaces;

with Ada.Strings.Unbounded;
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

   subtype JV is JSON_Value;

   --  A thin layer over GNATCOLL.JSON, whose Get is overloaded on its result type.
   function F (V : JV; Key : String) return JV is (Get (V, Key));
   function Item (V : JV; I : Positive) return JV is (Get (JSON_Array'(Get (V)), I));
   function Len (V : JV) return Natural is (Length (JSON_Array'(Get (V))));
   function Str (V : JV) return String is (UTF8_String'(Get (V)));
   function Bool (V : JV) return Boolean is (Boolean'(Get (V)));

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

   --  GNATCOLL.JSON reads a number with Long_Float'Value, which GNAT rounds correctly, so
   --  each number in a fixture reads as the binary64 value Scala wrote out.
   function Num (V : JV) return Long_Float is
     (case Kind (V) is
         when JSON_Float_Type => Get_Long_Float (V),
         when JSON_Int_Type   => Long_Float (Long_Long_Integer'(Get (V))),
         when others          => raise Constraint_Error with "not a number");

   function Int (V : JV) return Long_Integer is (Long_Integer'(Get (V)));
   function Nat (V : JV) return Natural is (Natural (Int (V)));

   function Floats (V : JV) return Real_Array is
   begin
      return A : Real_Array (1 .. Len (V)) do
         for I in 1 .. Len (V) loop
            A (I) := Num (Item (V, I));
         end loop;
      end return;
   end Floats;

   --  null is an infinite bound: minus infinity in lower, plus infinity in upper.
   function Bounds (V : JV; Null_As : Ext) return Ext_Array is
   begin
      return A : Ext_Array (1 .. Len (V)) do
         for I in 1 .. Len (V) loop
            if Kind (Item (V, I)) = JSON_Null_Type then
               A (I) := Null_As;
            else
               A (I) := Fin (Num (Item (V, I)));
            end if;
         end loop;
      end return;
   end Bounds;

   function Load (D : JV) return LP is
      Rows : constant Natural := Nat (F (D, "rows"));
      Cols : constant Natural := Nat (F (D, "cols"));
      Vals : constant JV := F (D, "values");
      Nnz  : constant Natural := Len (Vals);
   begin
      return P : LP (Cols, Rows, Nnz) do
         P.Objective := Floats (F (D, "objective"));
         P.Offset := Num (F (D, "objective_offset"));
         P.Rhs := Floats (F (D, "rhs"));
         P.Num_Eq := Nat (F (D, "num_equalities"));
         P.Lower := Bounds (F (D, "lower"), Minus_Infinity);
         P.Upper := Bounds (F (D, "upper"), Plus_Infinity);
         for R in 0 .. Rows loop
            P.A.Row_Ptr (R) := Nat (Item (F (D, "row_ptr"), R + 1));
         end loop;
         for K in 1 .. Nnz loop
            P.A.Col_Idx (K) := Nat (Item (F (D, "col_indices"), K)) + 1;
         end loop;
         P.A.Values := Floats (Vals);
      end return;
   end Load;

   function Status_Name (S : Solve_Status) return String is
     (case S is
         when Optimal           => "Optimal",
         when Primal_Infeasible => "PrimalInfeasible",
         when Dual_Infeasible   => "DualInfeasible",
         when Iteration_Limit   => "IterationLimit",
         when Numerical_Error   => "NumericalError");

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

   procedure Regressions is
      Top : constant Real := Big;
   begin
      Recession_Regression ("regression recession upwards", 1.0);
      Recession_Regression ("regression recession downwards", -1.0);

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
   end Regressions;

   procedure Run_Parsed (Name : String; D : JV);

   procedure Run_Fixture (Path, Name : String) is
      Text : Ada.Strings.Unbounded.Unbounded_String;
      File : File_Type;
   begin
      Open (File, In_File, Path);
      while not End_Of_File (File) loop
         Ada.Strings.Unbounded.Append (Text, Get_Line (File));
      end loop;
      Close (File);
      Run_Parsed (Name, Read (Text, Path));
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
   Put_Line ("  skipped: float32 and mixed (single-precision kernels and mixed precision are"
             & " not ported)");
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
