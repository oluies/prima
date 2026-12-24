--  The functions whose bits the solver path depends on, computing what Scala's Reproducible
--  and Java's StrictMath compute, as rust/prima-core/src/reproducible.rs does:
--
--  - Pow is fdlibm's e_pow.c, the algorithm of StrictMath.pow and of the Rust libm crate's
--    pow, restricted to a positive base;
--  - Hypot uses correctly rounded operations alone, scaled by the larger argument;
--  - Min and Max are java.lang.Math's, with -0.0 below +0.0. (No value here is NaN.)

package Prima.Reproducible with SPARK_Mode => On is

   --  The correctly rounded square root, with the bounds gnatprove needs: between X and 1.
   function Sqrt (X : Long_Float) return Long_Float
     with Pre  => X >= 0.0,
          Post => Sqrt'Result >= 0.0
            and then (if X <= 1.0 then Sqrt'Result in X .. 1.0 else Sqrt'Result in 1.0 .. X);

   --  fdlibm's pow (X, Y) for X > 0. Ok is False, and R meaningless, where fdlibm's answer would
   --  overflow, underflow or be subnormal, or where |Y| >= 1024 (unless Y is 2); the solver
   --  asks for none of these.
   procedure Pow (X, Y : Long_Float; R : out Long_Float; Ok : out Boolean)
     with Pre => X > 0.0 and then X <= Big and then abs Y <= Big;

   --  sqrt (a*a + b*b), computed as m * sqrt ((a/m)**2 + (b/m)**2) with m = max (|a|, |b|).
   function Hypot (A, B : Real) return Long_Float
     with Post => Hypot'Result >= 0.0 and then Hypot'Result <= 2.0 ** 510;

   function Min (A, B : Long_Float) return Long_Float
     with Post => Min'Result = A or else Min'Result = B;
   function Max (A, B : Long_Float) return Long_Float
     with Post => Max'Result = A or else Max'Result = B;

end Prima.Reproducible;
