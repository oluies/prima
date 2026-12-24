--  The bit patterns of binary64 values, for the parts of the reproducible functions that work on
--  them as fdlibm does.

with Interfaces; use Interfaces;

package Prima.Bits with SPARK_Mode => On is

   Exponent_Mask : constant Unsigned_64 := 16#7FF0_0000_0000_0000#;
   Sign_Mask     : constant Unsigned_64 := 16#8000_0000_0000_0000#;

   --  Whether a pattern encodes a finite value: its exponent field is not all ones.
   function Encodes_Finite (B : Unsigned_64) return Boolean is
     ((B and Exponent_Mask) /= Exponent_Mask);

   --  The pattern of X. Every Long_Float SPARK admits is finite, so the post holds; it is
   --  trusted, the body being an unchecked conversion SPARK cannot see through.
   function To_Bits (X : Long_Float) return Unsigned_64
     with Post => Encodes_Finite (To_Bits'Result);

   --  The value a pattern encodes. Only finite patterns are accepted, so the result is a value
   --  SPARK admits. Trusted, as To_Bits.
   function From_Bits (B : Unsigned_64) return Long_Float
     with Pre => Encodes_Finite (B);

   function High_Word (X : Long_Float) return Unsigned_32 is
     (Unsigned_32 (Shift_Right (To_Bits (X), 32)));

   function Low_Word (X : Long_Float) return Unsigned_32 is
     (Unsigned_32 (To_Bits (X) and 16#FFFF_FFFF#));

   --  Whether a high word has an exponent field other than all ones.
   function High_Encodes_Finite (H : Unsigned_32) return Boolean is
     ((H and 16#7FF0_0000#) /= 16#7FF0_0000#);

   --  X with its low word replaced: the exponent is in the high word, so it stays finite.
   function With_Low_Word (X : Long_Float; L : Unsigned_32) return Long_Float is
     (From_Bits ((To_Bits (X) and 16#FFFF_FFFF_0000_0000#) or Unsigned_64 (L)));

   --  X with its high word replaced by H, whose exponent field must not be all ones.
   function With_High_Word (X : Long_Float; H : Unsigned_32) return Long_Float is
     (From_Bits (Shift_Left (Unsigned_64 (H), 32) or (To_Bits (X) and 16#FFFF_FFFF#)))
     with Pre => High_Encodes_Finite (H);

   --  -0.0, as against +0.0, which compares equal to it.
   function Is_Negative_Zero (X : Long_Float) return Boolean is
     (X = 0.0 and then (To_Bits (X) and Sign_Mask) /= 0);

end Prima.Bits;
