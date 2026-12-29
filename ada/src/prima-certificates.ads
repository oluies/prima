--  Infeasibility and unboundedness certificates, as rust/prima-core/src/certificates.rs
--  computes them.
--
--  Each gives a dimensionless violation, or none when the direction cannot be a certificate.
--  Where Scala would compute a violation beyond Big (or an infinite one), this port gives none;
--  either way the direction is not accepted as a certificate. A direction whose value is too
--  small for its violation to count, or no more than rounding, gets a violation of at least 0.1.

with Prima.Problems; use Prima.Problems;

package Prima.Certificates with SPARK_Mode => On is

   type Violation is record
      Exists : Boolean := False;
      Value  : Real := 0.0;
   end record;

   --  How far Y is from proving the primal infeasible: a dual ray with q . y > 0 whose reduced
   --  costs the bounds absorb and that stays in the dual cone. Aty is A' y.
   function Primal_Infeasibility (P : LP; Y, Aty : Real_Array) return Violation
     with Pre => Valid (P) and then Y'First = 1 and then Y'Last = P.M
       and then Aty'First = 1 and then Aty'Last = P.N;

   --  How far D is from proving the problem unbounded: a primal ray with c . d < 0 that keeps
   --  every row and finite bound. Kd is A d.
   function Dual_Infeasibility (P : LP; D, Kd : Real_Array) return Violation
     with Pre => Valid (P) and then D'First = 1 and then D'Last = P.N
       and then Kd'First = 1 and then Kd'Last = P.M;

   type Classification is (None, Primal_Infeasible, Dual_Infeasible);

   --  Primal infeasibility first, then unboundedness, each against Tolerance.
   function Classify
     (P : LP; X, Y : Real_Array; Tolerance : Real; Kx, Kty : Real_Array) return Classification
     with Pre => Valid (P) and then X'First = 1 and then X'Last = P.N
       and then Kty'First = 1 and then Kty'Last = P.N
       and then Y'First = 1 and then Y'Last = P.M
       and then Kx'First = 1 and then Kx'Last = P.M;

end Prima.Certificates;
