with Interfaces.C; use Interfaces.C;
with Prima.Kkt;
with System; use System;

package body Prima.Highs with SPARK_Mode => Off is

   --  The part of highs_c_api.h used here. A HighsInt is an int, unless HiGHS was built with
   --  HIGHSINT64, which no release is.

   type Int_Array is array (Natural range <>) of aliased int with Convention => C;
   type Double_Array is array (Positive range <>) of aliased double with Convention => C;

   Status_Error    : constant int := -1;
   Row_Wise        : constant int := 2;
   Minimize        : constant int := 1;
   Model_Empty     : constant int := 6;
   Model_Optimal   : constant int := 7;
   Model_Infeasible : constant int := 8;
   Model_Unbounded : constant int := 10;
   Model_Iteration_Limit : constant int := 14;

   function Highs_Create return Address
     with Import, Convention => C, External_Name => "Highs_create";
   procedure Highs_Destroy (Highs : Address)
     with Import, Convention => C, External_Name => "Highs_destroy";
   function Set_Bool_Option (Highs : Address; Option : char_array; Value : int) return int
     with Import, Convention => C, External_Name => "Highs_setBoolOptionValue";
   function Set_String_Option (Highs : Address; Option, Value : char_array) return int
     with Import, Convention => C, External_Name => "Highs_setStringOptionValue";
   function Set_Double_Option (Highs : Address; Option : char_array; Value : double) return int
     with Import, Convention => C, External_Name => "Highs_setDoubleOptionValue";
   function Pass_LP
     (Highs : Address; Num_Col, Num_Row, Num_Nz, Format, Sense : int; Offset : double;
      Col_Cost, Col_Lower, Col_Upper, Row_Lower, Row_Upper : Double_Array;
      Starts, Index : Int_Array; Value : Double_Array) return int
     with Import, Convention => C, External_Name => "Highs_passLp";
   function Run (Highs : Address) return int
     with Import, Convention => C, External_Name => "Highs_run";
   function Get_Model_Status (Highs : Address) return int
     with Import, Convention => C, External_Name => "Highs_getModelStatus";
   function Get_Int_Info
     (Highs : Address; Name : char_array; Value : access int) return int
     with Import, Convention => C, External_Name => "Highs_getIntInfoValue";
   function Get_Solution
     (Highs : Address;
      Col_Value, Col_Dual, Row_Value, Row_Dual : in out Double_Array) return int
     with Import, Convention => C, External_Name => "Highs_getSolution";

   --  No bound. Take_As_Given has HiGHS read this, and no Real, as infinite.
   Unbounded : constant double := 1.0e300;

   --  HiGHS takes a coefficient this small or smaller for zero, and cannot be told not to.
   Dropped : constant := 1.0e-12;

   --  Options that stop HiGHS from changing the problem as it reads it. By default it drops
   --  coefficients up to 1e-9 and takes finite bounds from 1e20 for infinite, saying so in the
   --  log at most, and then answers for the problem that is left.
   function Take_As_Given (Highs : Address) return Boolean is
     (Set_Double_Option (Highs, To_C ("small_matrix_value"), Dropped) /= Status_Error
      and then Set_Double_Option (Highs, To_C ("large_matrix_value"), Unbounded) /= Status_Error
      and then Set_Double_Option (Highs, To_C ("infinite_bound"), Unbounded) /= Status_Error
      and then Set_Double_Option (Highs, To_C ("infinite_cost"), Unbounded) /= Status_Error);

   function To_C (E : Ext) return double is
     (case E.Kind is
         when Neg_Inf => -Unbounded,
         when Finite  => double (E.V),
         when Pos_Inf => Unbounded);

   function To_C (A : Real_Array) return Double_Array is
   begin
      return R : Double_Array (A'Range) do
         for I in A'Range loop
            R (I) := double (A (I));
         end loop;
      end return;
   end To_C;

   --  Give P to HiGHS and run it. False if it fails at either.
   function Ran (Highs : Address; P : LP; Presolve : Boolean) return Boolean is
      Lower, Upper : Double_Array (1 .. P.N);
      Row_Upper    : Double_Array (1 .. P.M) := [others => Unbounded];
      Starts       : Int_Array (0 .. P.M);
      Columns      : Int_Array (1 .. P.A.Nnz);
   begin
      for J in 1 .. P.N loop
         Lower (J) := To_C (P.Lower (J));
         Upper (J) := To_C (P.Upper (J));
      end loop;
      --  A x = q for the equalities, A x >= q for the rest.
      for R in 1 .. P.Num_Eq loop
         Row_Upper (R) := double (P.Rhs (R));
      end loop;
      for R in Starts'Range loop
         Starts (R) := int (P.A.Row_Ptr (R));
      end loop;
      for K in Columns'Range loop
         Columns (K) := int (P.A.Col_Idx (K) - 1);
      end loop;
      --  The options first: HiGHS applies them as it takes the problem.
      return Set_Bool_Option (Highs, To_C ("output_flag"), 0) /= Status_Error
        and then Take_As_Given (Highs)
        and then (Presolve
                  or else Set_String_Option (Highs, To_C ("presolve"), To_C ("off"))
                          /= Status_Error)
        and then Pass_LP
          (Highs, int (P.N), int (P.M), int (P.A.Nnz), Row_Wise, Minimize, double (P.Offset),
           To_C (P.Objective), Lower, Upper, To_C (P.Rhs), Row_Upper, Starts, Columns,
           To_C (P.A.Values)) /= Status_Error
        and then Run (Highs) /= Status_Error;
   end Ran;

   --  Copy a vector back. Not Ok if a number is not a Real; a NaN is not.
   procedure From_C (From : Double_Array; To : out Real_Array; Ok : in out Boolean) is
   begin
      To := [others => 0.0];
      for I in From'Range loop
         if From (I) >= double (Real'First) and then From (I) <= double (Real'Last) then
            To (I) := Real (From (I));
         else
            Ok := False;
         end if;
      end loop;
   end From_C;

   --  Whether x = () satisfies the rows, which then say 0 = q or 0 >= q.
   function Rows_Hold_At_Zero (P : LP) return Boolean is
     (for all R in 1 .. P.M =>
        (if R <= P.Num_Eq then P.Rhs (R) = 0.0 else P.Rhs (R) <= 0.0));

   procedure Read_Solution (Highs : Address; P : LP; S : in out Prima.Pdhg.Solution) is
      Primal, Reduced : Double_Array (1 .. P.N) := [others => 0.0];
      Activity, Dual  : Double_Array (1 .. P.M) := [others => 0.0];
      Ok, Evaluated   : Boolean;
   begin
      --  Without columns HiGHS has no solution to give; zero duals are optimal then.
      Ok := P.N = 0 or else Get_Solution (Highs, Primal, Reduced, Activity, Dual) /= Status_Error;
      From_C (Primal, S.Primal, Ok);
      From_C (Dual, S.Dual, Ok);
      From_C (Reduced, S.Reduced_Costs, Ok);
      Prima.Kkt.Evaluate (P, S.Primal, S.Dual, S.Kkt, Evaluated);
      if Ok and then Evaluated then
         S.Status := Optimal;
         S.Objective_Value := S.Kkt.Primal_Objective;
         S.Dual_Objective_Value := S.Kkt.Dual_Objective;
      else
         S.Status := Numerical_Error;
         S.Primal := [others => 0.0];
         S.Dual := [others => 0.0];
         S.Reduced_Costs := [others => 0.0];
         S.Kkt := (others => 0.0);
      end if;
   end Read_Solution;

   function Count (Highs : Address; Name : String) return Natural is
      Value : aliased int := 0;
   begin
      return (if Get_Int_Info (Highs, To_C (Name), Value'Access) /= Status_Error
                and then Value > 0
              then Natural (Value) else 0);
   end Count;

   procedure Solve (P : LP; S : out Prima.Pdhg.Solution; Presolve : Boolean := True) is
      Highs : Address := Null_Address;
      Model : int;
   begin
      S := (N => P.N, M => P.M, others => <>);
      if (for some V of P.A.Values => V /= 0.0 and then abs V <= Dropped) then
         return;
      end if;
      Highs := Highs_Create;
      if Highs = Null_Address then
         return;
      end if;
      if Ran (Highs, P, Presolve) then
         Model := Get_Model_Status (Highs);
         S.Iterations := Count (Highs, "simplex_iteration_count")
           + Count (Highs, "ipm_iteration_count");
         if Model = Model_Optimal
           or else (Model = Model_Empty and then Rows_Hold_At_Zero (P))
         then
            Read_Solution (Highs, P, S);
         elsif Model = Model_Infeasible or else Model = Model_Empty then
            S.Status := Primal_Infeasible;
         elsif Model = Model_Unbounded then
            S.Status := Dual_Infeasible;
         elsif Model = Model_Iteration_Limit then
            S.Status := Iteration_Limit;
         end if;
      end if;
      Highs_Destroy (Highs);
   exception
      when others =>
         --  Destroying the null handle does nothing.
         Highs_Destroy (Highs);
         raise;
   end Solve;

end Prima.Highs;
