--  Checked floating-point steps. Each computes exactly the IEEE operation its name says, in the
--  order written, and stores the result only if it is a Real; otherwise it clears Ok and leaves
--  the target alone. A caller that finds Ok cleared reports a numerical error.

package Prima.Arith with SPARK_Mode => On is

   --  S := S + T.
   procedure Add (S : in out Real; T : Long_Float; Ok : in out Boolean)
     with Pre => abs T <= 2.0 ** 1000,
          Post => (if abs (S'Old + T) <= Big then S = S'Old + T and then Ok = Ok'Old
                   else S = S'Old and then not Ok);
   pragma Inline (Add);

   --  Target := X.
   procedure Store (Target : in out Real; X : Long_Float; Ok : in out Boolean)
     with Post => (if abs X <= Big then Target = X and then Ok = Ok'Old
                   else Target = Target'Old and then not Ok);
   pragma Inline (Store);

   --  (Big * Big = 2**1000, so each result below is finite.)

   function Ratio (V, M : Real) return Long_Float is (V / M)
     with Pre => M > 0.0 and then abs V <= M, Post => abs Ratio'Result <= 1.0;

   --  V / M with M far enough from zero that the quotient cannot overflow.
   function Quotient (V, M : Real) return Long_Float is (V / M)
     with Pre => abs M >= Tiny, Post => abs Quotient'Result <= 2.0 ** 1001;

   function Product (A, B : Real) return Long_Float is (A * B)
     with Post => abs Product'Result <= 2.0 ** 1001;

end Prima.Arith;
