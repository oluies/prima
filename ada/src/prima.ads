--  Prima's core in SPARK: shared types.
--
--  Every floating-point value the solver stores is a Real: an IEEE binary64 number no larger in
--  magnitude than Big. The cap is what lets gnatprove show that no operation overflows: a product
--  of two Reals, or a sum of two such products, stays inside binary64's range. Where the
--  Scala and Rust ports would carry on with a value beyond Big (and, past 2**1024, with an
--  infinity), this port reports a numerical error instead; see README.md.
--
--  Infinite bounds, which Scala and Rust hold as IEEE infinities, are Ext values here: SPARK
--  models only finite floating-point values.

package Prima with SPARK_Mode => On, Pure is

   pragma Compile_Time_Error
     (Long_Float'Machine_Radix /= 2
      or else Long_Float'Machine_Mantissa /= 53
      or else Long_Float'Machine_Emax /= 1024
      or else Long_Float'Machine_Emin /= -1021
      or else Long_Float'Size /= 64
      or else not Long_Float'Signed_Zeros
      or else not Long_Float'Denorm,
      "Long_Float must be IEEE 754 binary64");

   Big  : constant := 2.0 ** 500;
   Tiny : constant := 2.0 ** (-500);

   subtype Real is Long_Float range -Big .. Big;

   --  Rows, columns and non-zeros are each at most Max_Size.
   Max_Size : constant := 2 ** 28;
   subtype Count is Natural range 0 .. Max_Size;
   subtype Pos is Positive range 1 .. Max_Size;

   type Real_Array is array (Pos range <>) of Real;
   type Pos_Array is array (Pos range <>) of Pos;
   type Count_Array is array (Natural range <>) of Count;
   type Bool_Array is array (Pos range <>) of Boolean;

   --  A bound: finite, or one of the two infinities.
   type Ext_Kind is (Neg_Inf, Finite, Pos_Inf);
   type Ext is record
      Kind : Ext_Kind := Finite;
      V    : Real := 0.0;
   end record;
   type Ext_Array is array (Pos range <>) of Ext;

   Minus_Infinity : constant Ext := (Kind => Neg_Inf, V => 0.0);
   Plus_Infinity  : constant Ext := (Kind => Pos_Inf, V => 0.0);
   function Fin (V : Real) return Ext is ((Kind => Finite, V => V));

   function Is_Finite (E : Ext) return Boolean is (E.Kind = Finite);

   --  Status of a solve, with the names the fixtures record.
   type Solve_Status is
     (Optimal, Primal_Infeasible, Dual_Infeasible, Iteration_Limit, Numerical_Error);

   function Is_Conclusive (S : Solve_Status) return Boolean is
     (S in Optimal | Primal_Infeasible | Dual_Infeasible);

end Prima;
