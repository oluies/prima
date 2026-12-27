--  Prima.Highs against Scala's recorded answers on fixtures/lp. HiGHS shares no code with
--  either Prima, so this checks the translation to it. Within a tolerance: the bits are
--  Prima's alone.
--
--  Usage: highs_conformance [fixtures/lp directory]

with Ada.Command_Line;
with Ada.Directories; use Ada.Directories;
with Ada.Text_IO; use Ada.Text_IO;
with Fixtures; use Fixtures;
with Prima; use Prima;
with Prima.Highs;
with Prima.Pdhg; use Prima.Pdhg;
with Prima.Problems; use Prima.Problems;
with Prima.Sparse; use Prima.Sparse;

procedure Highs_Conformance is

   Failures, Seen, Optima, Others_Seen : Natural := 0;

   procedure Check (Ok : Boolean; Name, What : String) is
   begin
      if not Ok then
         Failures := Failures + 1;
         Put_Line ("FAIL " & Name & ": " & What);
      end if;
   end Check;

   function Close (A, B : Long_Float) return Boolean is
     (abs (A - B) <= 1.0e-6 * Long_Float'Max (1.0, Long_Float'Max (abs A, abs B)));

   procedure Check_Fixture (Name : String; D : JV; Presolve : Boolean) is
      P       : constant LP := Load (D);
      S       : Solution (P.N, P.M);
      Want    : constant JV := F (D, "scala");
      T       : constant Matrix := Transpose (P.A);
      Aty     : Real_Array (1 .. P.N);
      Ok      : Boolean;
   begin
      Prima.Highs.Solve (P, S, Presolve);
      Check (Status_Name (S.Status) = Str (F (Want, "status")), Name,
             "status " & S.Status'Image);
      if S.Status /= Optimal then
         Others_Seen := Others_Seen + 1;
         return;
      end if;
      Optima := Optima + 1;
      Check (Close (S.Objective_Value, Num (F (Want, "objective"))), Name,
             "objective" & S.Objective_Value'Image);
      --  The duals may be another optimal set than Scala's, so they are held to what makes
      --  them optimal: their signs, stationarity (the residual) and no gap.
      Check (S.Kkt.Primal_Residual_Norm < 1.0e-6, Name, "the primal residual");
      Check (S.Kkt.Dual_Residual_Norm < 1.0e-6, Name, "the dual residual");
      Check (Close (S.Dual_Objective_Value, S.Objective_Value), Name, "the duality gap");
      Check ((for all R in P.Num_Eq + 1 .. P.M => S.Dual (R) >= -1.0e-9), Name, "a dual's sign");
      Multiply (T, S.Dual, Aty, Ok);
      Check (Ok and then (for all J in 1 .. P.N =>
                            Close (S.Reduced_Costs (J), P.Objective (J) - Aty (J))),
             Name, "the reduced costs");
   end Check_Fixture;

   --  No columns, so the row says 0 >= Q, which HiGHS does not look at.
   procedure Check_Empty (Q : Real; Want : Solve_Status) is
      P : constant LP (0, 1, 0) :=
        (N => 0, M => 1, Nnz => 0, Objective => [], Offset => 7.0,
         A => (Rows => 1, Cols => 0, Nnz => 0, Row_Ptr => [0, 0], Col_Idx => [], Values => []),
         Rhs => [Q], Num_Eq => 0, Lower => [], Upper => []);
      S : Solution (0, 1);
   begin
      Prima.Highs.Solve (P, S);
      Check (S.Status = Want, "no columns, 0 >=" & Q'Image, S.Status'Image);
      Check (S.Status /= Optimal or else S.Objective_Value = 7.0, "no columns", "the objective");
   end Check_Empty;

   --  min X + 7 with A * X >= Q and X >= Lower. HiGHS's defaults drop a small A and take a large
   --  finite bound for infinite.
   procedure Check_One_Row (A, Q : Real; Lower : Ext; Want : Solve_Status; X : Real := 0.0) is
      P : constant LP (1, 1, 1) :=
        (N => 1, M => 1, Nnz => 1, Objective => [1.0], Offset => 7.0,
         A => (Rows => 1, Cols => 1, Nnz => 1, Row_Ptr => [0, 1], Col_Idx => [1], Values => [A]),
         Rhs => [Q], Num_Eq => 0, Lower => [Lower], Upper => [Plus_Infinity]);
      S    : Solution (1, 1);
      Name : constant String := A'Image & " X >=" & Q'Image;
   begin
      Prima.Highs.Solve (P, S);
      Check (S.Status = Want, Name, S.Status'Image);
      if S.Status = Optimal then
         Check (Close (S.Primal (1), X), Name, "X is" & S.Primal (1)'Image);
         Check (Close (S.Objective_Value, X + 7.0), Name, "objective" & S.Objective_Value'Image);
      end if;
   end Check_One_Row;

   Dir : constant String :=
     (if Ada.Command_Line.Argument_Count >= 1 then Ada.Command_Line.Argument (1)
      else "../../fixtures/lp");
   Search : Search_Type;
   Item   : Directory_Entry_Type;

begin
   Start_Search (Search, Dir, "*.json");
   while More_Entries (Search) loop
      Get_Next_Entry (Search, Item);
      Seen := Seen + 1;
      for Presolve in Boolean loop
         Check_Fixture (Base_Name (Simple_Name (Item)), Read_File (Full_Name (Item)), Presolve);
      end loop;
   end loop;
   End_Search (Search);
   Check_Empty (0.0, Optimal);
   Check_Empty (1.0, Primal_Infeasible);
   Check_One_Row (1.0e-10, 1.0, Fin (0.0), Optimal, X => 1.0e10);
   Check_One_Row (1.0, -1.0e21, Fin (-1.0e20), Optimal, X => -1.0e20);
   Check_One_Row (1.0, -1.0e20, Minus_Infinity, Optimal, X => -1.0e20);
   Check_One_Row (1.0e16, 1.0e16, Fin (0.0), Optimal, X => 1.0);
   Check_One_Row (1.0, 3.0, Fin (0.0), Optimal, X => 3.0);
   Check_One_Row (1.0e-12, 1.0, Fin (0.0), Numerical_Error);

   Put_Line ("HiGHS:" & Seen'Image & " fixtures, each with and without presolve:"
             & Optima'Image & " optima and" & Others_Seen'Image & " others");
   Check (Seen >= 28 and then Optima >= 48 and then Others_Seen >= 8, "suite",
          "too few fixtures were compared");
   if Failures > 0 then
      Put_Line ("FAILED:" & Failures'Image & " failures");
      Ada.Command_Line.Set_Exit_Status (Ada.Command_Line.Failure);
   else
      Put_Line ("PASSED");
   end if;
end Highs_Conformance;
