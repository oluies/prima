with Ada.Unchecked_Conversion;

--  Trusted: the two unchecked conversions between Long_Float and its bit pattern. SPARK
--  rejects a conversion into a floating-point type because some patterns (NaN, the infinities)
--  are values it does not model; From_Bits's precondition excludes exactly those.
package body Prima.Bits with SPARK_Mode => Off is

   function UC_To is new Ada.Unchecked_Conversion (Long_Float, Unsigned_64);
   function UC_From is new Ada.Unchecked_Conversion (Unsigned_64, Long_Float);

   function To_Bits (X : Long_Float) return Unsigned_64 is (UC_To (X));
   function From_Bits (B : Unsigned_64) return Long_Float is (UC_From (B));

end Prima.Bits;
