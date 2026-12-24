--  The KKT error of a primal-dual pair, as rust/prima-core/src/kkt.rs computes it.

with Prima.Problems; use Prima.Problems;

package Prima.Kkt with SPARK_Mode => On is

   type Kkt_Error is record
      Primal_Residual_Norm : Real := 0.0;
      Dual_Residual_Norm   : Real := 0.0;
      Primal_Objective     : Real := 0.0;
      Dual_Objective       : Real := 0.0;
   end record;

   --  sqrt (w r_p**2 + r_d**2 / w + gap**2), the error a restart is judged by.
   procedure Weighted
     (E : Kkt_Error; Primal_Weight : Real; Result : out Real; Ok : out Boolean)
     with Pre => Primal_Weight >= Tiny, Post => (if Ok then Result >= 0.0);

   --  Whether E meets the PDLP-style tolerances: each criterion gets an absolute slack plus a
   --  share of the matching data norm.
   function Converged
     (E : Kkt_Error; Rhs_Norm, Objective_Norm, Eps_Abs, Eps_Rel : Real) return Boolean;

   --  sqrt (sum a_i**2), summed in order.
   procedure Norm2 (A : Real_Array; Result : out Real; Ok : out Boolean)
     with Post => Result >= 0.0;

   --  Evaluate x and y against P, with A x and A' y already known. x is assumed to lie in its
   --  box and y in the dual cone; neither is re-checked.
   procedure Evaluate_With
     (P : LP; X, Y, Ax, Aty : Real_Array; E : out Kkt_Error; Ok : out Boolean)
     with Pre => Valid (P) and then X'First = 1 and then X'Last = P.N
       and then Aty'First = 1 and then Aty'Last = P.N
       and then Y'First = 1 and then Y'Last = P.M
       and then Ax'First = 1 and then Ax'Last = P.M;

   procedure Evaluate (P : LP; X, Y : Real_Array; E : out Kkt_Error; Ok : out Boolean)
     with Pre => Valid (P) and then X'First = 1 and then X'Last = P.N
       and then Y'First = 1 and then Y'Last = P.M;

end Prima.Kkt;
