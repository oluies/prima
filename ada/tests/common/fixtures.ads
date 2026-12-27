--  Reading the shared fixtures (formats in fixtures/README.md), for the programs that check a
--  solver against them.

with GNATCOLL.JSON; use GNATCOLL.JSON;
with Prima; use Prima;
with Prima.Problems; use Prima.Problems;

package Fixtures is

   subtype JV is JSON_Value;

   --  A thin layer over GNATCOLL.JSON, whose Get is overloaded on its result type.
   function F (V : JV; Key : String) return JV is (Get (V, Key));
   function Item (V : JV; I : Positive) return JV is (Get (JSON_Array'(Get (V)), I));
   function Len (V : JV) return Natural is (Length (JSON_Array'(Get (V))));
   function Str (V : JV) return String is (UTF8_String'(Get (V)));
   function Bool (V : JV) return Boolean is (Boolean'(Get (V)));

   function Num (V : JV) return Long_Float;
   function Int (V : JV) return Long_Integer is (Long_Integer'(Get (V)));
   function Nat (V : JV) return Natural is (Natural (Int (V)));

   function Floats (V : JV) return Real_Array;

   --  null is an infinite bound: minus infinity in lower, plus infinity in upper.
   function Bounds (V : JV; Null_As : Ext) return Ext_Array;

   function Load (D : JV) return LP;

   function Read_File (Path : String) return JV;

   function Status_Name (S : Solve_Status) return String is
     (case S is
         when Optimal           => "Optimal",
         when Primal_Infeasible => "PrimalInfeasible",
         when Dual_Infeasible   => "DualInfeasible",
         when Iteration_Limit   => "IterationLimit",
         when Numerical_Error   => "NumericalError");

end Fixtures;
