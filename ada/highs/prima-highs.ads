--  HiGHS behind the same types: an LP in, a Solution out.
--
--  Outside SPARK, and outside prima_spark.gpr: this calls a C library, of which nothing is
--  proved, so it has a project of its own (prima_highs.gpr) and the proved packages do not
--  depend on it. The bit-for-bit agreement between Prima's ports says nothing about it either.
--
--  HiGHS is a simplex and interior-point solver. It ends at a vertex, exact but for rounding,
--  and on small and medium problems it is far faster than PDHG.

with Prima.Pdhg;
with Prima.Problems; use Prima.Problems;

package Prima.Highs with SPARK_Mode => Off is

   --  The solution carries numbers only when the status is Optimal; otherwise its vectors are
   --  zero. The duals have Prima's sign, each the derivative of the objective with respect to
   --  its row's right-hand side, and Kkt is computed here from the point and the duals. The
   --  restarts, the final step size and the final primal weight are zero.
   --
   --  An answer with a number that is not a Real is a Numerical_Error, as it is from Pdhg. So is
   --  a problem with a coefficient other than zero of 1.0e-12 or less, which HiGHS would drop.
   procedure Solve (P : LP; S : out Prima.Pdhg.Solution; Presolve : Boolean := True)
     with Pre => Valid (P) and then S.N = P.N and then S.M = P.M;

end Prima.Highs;
