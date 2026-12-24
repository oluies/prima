--  The LP in canonical form, as rust/prima-core/src/problem.rs has it: minimise
--  Objective . x + Offset subject to the first Num_Eq rows of A x equal to Rhs, the rest at
--  least Rhs, and Lower <= x <= Upper, where a bound may be infinite.

with Prima.Sparse; use Prima.Sparse;

package Prima.Problems with SPARK_Mode => On is

   type LP (N, M, Nnz : Count) is record
      Objective : Real_Array (1 .. N);
      Offset    : Real;
      A         : Matrix (M, N, Nnz);
      Rhs       : Real_Array (1 .. M);
      Num_Eq    : Count;
      Lower     : Ext_Array (1 .. N);
      Upper     : Ext_Array (1 .. N);
   end record;

   --  A lower bound is never +inf and an upper bound never -inf.
   function Valid_Box (Lower, Upper : Ext_Array) return Boolean is
     (Lower'First = Upper'First and then Lower'Last = Upper'Last
      and then (for all J in Lower'Range =>
                  Lower (J).Kind /= Pos_Inf and then Upper (J).Kind /= Neg_Inf));

   function Valid (P : LP) return Boolean is
     (Valid (P.A) and then P.Num_Eq <= P.M and then Valid_Box (P.Lower, P.Upper));

   --  Offset + c . x, summed starting from the offset, as Scala's primalObjective.
   procedure Primal_Objective (P : LP; X : Real_Array; Result : out Real; Ok : out Boolean)
     with Pre => X'First = 1 and then X'Last = P.N;

end Prima.Problems;
