with Ada.Numerics.Long_Elementary_Functions;
with Interfaces; use Interfaces;
with Prima.Bits; use Prima.Bits;

package body Prima.Reproducible with SPARK_Mode => On is

   function Sqrt (X : Long_Float) return Long_Float is
      R : constant Long_Float := Ada.Numerics.Long_Elementary_Functions.Sqrt (X);
   begin
      --  ASSUME (sqrt-bounds): IEEE 754 square root is correctly rounded, and for x >= 0 the
      --  exact root lies between x and 1; x and 1 are representable, so rounding, which is
      --  monotone, keeps the result between them. The library's contract states only that the
      --  result is non-negative, so this fact is assumed rather than proved.
      pragma Assume (if X <= 1.0 then R in X .. 1.0 else R in 1.0 .. X);
      return R;
   end Sqrt;

   --  fdlibm's constants, by value; the decimal forms round to the hexadecimal ones given.
   type Pair is array (0 .. 1) of Long_Float;
   BP   : constant Pair := [1.0, 1.5];
   DP_H : constant Pair := [0.0, 5.84962487220764160156e-01]; --  0x3fe2b803_40000000
   DP_L : constant Pair := [0.0, 1.35003920212974897128e-08]; --  0x3E4CFDEB_43CFD006
   TWO53 : constant := 9007199254740992.0;

   L1 : constant := 5.99999999999994648725e-01; --  0x3fe33333_33333303
   L2 : constant := 4.28571428578550184252e-01; --  0x3fdb6db6_db6fabff
   L3 : constant := 3.33333329818377432918e-01; --  0x3fd55555_518f264d
   L4 : constant := 2.72728123808534006489e-01; --  0x3fd17460_a91d4101
   L5 : constant := 2.30660745775561754067e-01; --  0x3fcd864a_93c9db65
   L6 : constant := 2.06975017800338417784e-01; --  0x3fca7e28_4a454eef
   P1 : constant := 1.66666666666666019037e-01; --  0x3fc55555_5555553e
   P2 : constant := -2.77777777770155933842e-03; --  0xbf66c16c_16bebd93
   P3 : constant := 6.61375632143793436117e-05; --  0x3f11566a_af25de2c
   P4 : constant := -1.65339022054652515390e-06; --  0xbebbbd41_c5d26bf1
   P5 : constant := 4.13813679705723846039e-08; --  0x3e663769_72bea4d0
   LG2   : constant := 6.93147180559945286227e-01; --  0x3fe62e42_fefa39ef
   LG2_H : constant := 6.93147182464599609375e-01; --  0x3fe62e43_00000000
   LG2_L : constant := -1.90465429995776804525e-09; --  0xbe205c61_0ca86c39
   CP    : constant := 9.61796693925975554329e-01; --  0x3feec709_dc3a03fd = 2/(3 ln 2)
   CP_H  : constant := 9.61796700954437255859e-01; --  0x3feec709_e0000000
   CP_L  : constant := -7.02846165095275826516e-09; --  0xbe3e2fe0_145b01f5


   --  The floating-point steps of fdlibm's pow, one expression each, so that gnatprove reasons
   --  about each with only the bounds it needs. Pow checks every intermediate value against
   --  the next step's precondition before taking it; each check holds by fdlibm's analysis, and
   --  a failing one reports failure rather than computing.

   subtype Unit is Long_Float range -1.0 .. 1.0;
   subtype B8 is Long_Float range -8.0 .. 8.0;
   subtype B16 is Long_Float range -16.0 .. 16.0;
   subtype B64 is Long_Float range -64.0 .. 64.0;
   subtype B128 is Long_Float range -128.0 .. 128.0;
   subtype B2048 is Long_Float range -2048.0 .. 2048.0;

   function S_L_Of (V, U, S_H : Unit; T_H, T_L : B8) return Long_Float is
     (V * ((U - S_H * T_H) - S_H * T_L));
   function T_L0_Of (Ax : B8; T_H, Bp : B8) return Long_Float is (Ax - (T_H - Bp));
   function Log_Poly (S2 : Unit) return Long_Float is
     (S2 * S2 * (L1 + S2 * (L2 + S2 * (L3 + S2 * (L4 + S2 * (L5 + S2 * L6))))));
   function R1_Of (R0 : B8; S_L, S_H, SS : Unit) return Long_Float is (R0 + S_L * (S_H + SS));
   function Three_Plus (S2 : Unit; R1 : B16) return Long_Float is (3.0 + S2 + R1);
   function T_L_Of (R1, T_H : B16; S2 : Unit) return Long_Float is (R1 - ((T_H - 3.0) - S2));
   function Times (A : B16; B : B16) return Long_Float is (A * B);
   function V2_Of (S_L : Unit; T_H, T_L : B16; SS : Unit) return Long_Float is
     (S_L * T_H + T_L * SS);
   function Sum (A, B : B64) return Long_Float is (A + B);
   function P_L_Of (V2, P_H, U2 : B128) return Long_Float is (V2 - (P_H - U2));
   function Z_L_Of (P_H, P_L : B128; Dp_L : Unit) return Long_Float is
     (CP_L * P_H + P_L * CP + Dp_L);
   function T1_Raw (Z_H, Z_L : B128; Dp_H : Unit; T : B2048) return Long_Float is
     (((Z_H + Z_L) + Dp_H) + T);
   function T2_Of (Z_L : B128; T1, T : B2048; Dp_H : Unit; Z_H : B128) return Long_Float is
     (Z_L - (((T1 - T) - Dp_H) - Z_H));
   subtype T1_Range is Long_Float range -2.0 .. 1.0;
   function Exp_Tail (Z1 : Unit; T1b : T1_Range; W : Unit) return Long_Float is
     ((Z1 * T1b) / (T1b - 2.0) - (W + Z1 * W));
   function One_Minus (RR : B8; Z1 : Unit) return Long_Float is (1.0 - (RR - Z1));
   function Exp_Poly (T : Unit) return Long_Float is
     (T * (P1 + T * (P2 + T * (P3 + T * (P4 + T * P5)))));

   --  log2 (x) = t1 + t2 for a normalised x in [sqrt(3)/2, sqrt(3)), its exponent N and
   --  interval K, as the else-branch of fdlibm's "|y| is huge" test computes it.
   procedure Log2_Of
     (Ax : Long_Float; K : Natural; N : Integer; T1, T2 : out Long_Float; Ok : out Boolean)
     with Pre => Ax in 0.5 .. 2.0 and then K <= 1 and then N in -1100 .. 1100,
          Post => (if Ok then abs T1 <= 2048.0 and then abs T2 <= 1.0)
   is
      U   : constant Long_Float := Ax - BP (K);
      V   : constant Long_Float := 1.0 / (Ax + BP (K));
      SS  : constant Long_Float := U * V;
      S_H : constant Long_Float := With_Low_Word (SS, 0);
      Ix  : constant Unsigned_32 := High_Word (Ax);
      --  t_h = ax + bp[k], high part
      TW  : constant Unsigned_32 :=
        ((Shift_Right (Ix, 1) or 16#2000_0000#) + 16#0008_0000#)
        + Shift_Left (Unsigned_32 (K), 18);
      T_H0, T_L0, S_L, S2a, R0, R1, S2, T_H, T_L, U2, V2, P_H, P_L, Z_H, Z_L, T : Long_Float;
   begin
      T1 := 0.0;
      T2 := 0.0;
      Ok := False;
      --  Each "return" below is unreachable: fdlibm's analysis bounds every value tested.
      --  |ax - bp[k]| < 1 < ax + bp[k], and dropping low bits only shrinks ss.
      if not (abs U <= 1.0 and then V in 0.0 .. 1.0 and then abs SS <= 1.0
              and then abs S_H <= 1.0 and then High_Encodes_Finite (TW))
      then
         return;
      end if;
      --  t_h is ax + bp[k] to 21 bits, t_l the rest.
      T_H0 := With_High_Word (0.0, TW);
      if T_H0 not in 1.0 .. 4.0 then
         return;
      end if;
      T_L0 := T_L0_Of (Ax, T_H0, BP (K));
      if abs T_L0 > 8.0 then
         return;
      end if;
      --  s_l is the rounding error of ss; the polynomial is below 3 on [0, 1].
      S_L := S_L_Of (V, U, S_H, T_H0, T_L0);
      S2a := SS * SS;
      if not (abs S_L <= 1.0 and then S2a in 0.0 .. 1.0) then
         return;
      end if;
      R0 := Log_Poly (S2a);
      if abs R0 > 8.0 then
         return;
      end if;
      R1 := R1_Of (R0, S_L, S_H, SS);
      S2 := S_H * S_H;
      if not (abs R1 <= 16.0 and then S2 in 0.0 .. 1.0) then
         return;
      end if;
      --  3 + s2 + r lies in [3, 15).
      T_H := With_Low_Word (Three_Plus (S2, R1), 0);
      if T_H not in 0.0 .. 16.0 then
         return;
      end if;
      T_L := T_L_Of (R1, T_H, S2);
      if abs T_L > 16.0 then
         return;
      end if;
      --  u + v = ss * (1 + ...)
      U2 := Times (S_H, T_H);
      V2 := V2_Of (S_L, T_H, T_L, SS);
      if not (abs U2 <= 16.0 and then abs V2 <= 64.0) then
         return;
      end if;
      --  2 / (3 log2) * (ss + ...)
      P_H := With_Low_Word (Sum (U2, V2), 0);
      if abs P_H > 128.0 then
         return;
      end if;
      P_L := P_L_Of (V2, P_H, U2);
      if abs P_L > 128.0 then
         return;
      end if;
      Z_H := CP_H * P_H;
      Z_L := Z_L_Of (P_H, P_L, DP_L (K));
      if not (abs Z_H <= 128.0 and then abs Z_L <= 128.0) then
         return;
      end if;
      --  log2(ax) = (ss + ...) * 2/(3 log2) = n + dp_h + z_h + z_l, below 1101 in magnitude.
      T := Long_Float (N);
      if abs T > 2048.0 then
         return;
      end if;
      T1 := With_Low_Word (T1_Raw (Z_H, Z_L, DP_H (K), T), 0);
      if abs T1 > 2048.0 then
         return;
      end if;
      --  t2 is the part of log2(ax) that t1 drops.
      T2 := T2_Of (Z_L, T1, T, DP_H (K), Z_H);
      if abs T2 > 1.0 then
         return;
      end if;
      Ok := True;
   end Log2_Of;

   --  2 ** (p_h + p_l), for |p_h + p_l| < 1075, as the tail of fdlibm's pow computes it.
   procedure Exp2_Of (P_L0, P_H0 : Long_Float; R : out Long_Float; Ok : out Boolean)
     with Pre => abs P_L0 <= 4.0 and then abs P_H0 <= 2048.0
   is
      Z0 : constant Long_Float := P_L0 + P_H0;
      J  : constant Unsigned_32 := High_Word (Z0);
      J_Abs : constant Unsigned_32 := J and 16#7FFF_FFFF#;
      Z_Negative : constant Boolean := (J and 16#8000_0000#) /= 0;
      P_H : Long_Float := P_H0;
      N : Integer := 0;
      K : constant Integer := Integer (Shift_Right (J_Abs, 20) and 16#7FF#) - 16#3FF#;
   begin
      R := 1.0;
      Ok := False;
      --  z >= 1024 overflows and z <= -1075 underflows; the solver asks for neither.
      if (not Z_Negative and then J >= 16#4090_0000#) or else J_Abs >= 16#4090_CC00# then
         return;
      end if;
      if J_Abs > 16#3FE0_0000# then
         --  |z| > 0.5: n = [z + 0.5]
         if K < -1 then
            return;  --  Unreachable: J_Abs > 16#3FE0_0000# makes K at least -1.
         end if;
         declare
            NW : constant Unsigned_32 := J + Shift_Right (16#0010_0000#, K + 1);
            K2 : constant Integer :=
              Integer (Shift_Right (NW and 16#7FFF_FFFF#, 20) and 16#7FF#) - 16#3FF#;
         begin
            if K2 not in 0 .. 20 then
               return;  --  Unreachable: 0.5 < |z| < 1075 puts [z + 0.5] in 1 .. 1075.
            end if;
            declare
               TW : constant Unsigned_32 := NW and not Shift_Right (16#000F_FFFF#, K2);
            begin
               if not High_Encodes_Finite (TW) then
                  return;  --  Unreachable: TW is the high word of a number below 2048.
               end if;
               declare
                  T : constant Long_Float := With_High_Word (0.0, TW);
               begin
                  if not (abs T <= 2048.0) then
                     return;  --  Unreachable: t is z rounded to an integer.
                  end if;
                  N := Integer
                    (Shift_Right ((NW and 16#000F_FFFF#) or 16#0010_0000#, 20 - K2)
                     and 16#001F_FFFF#);
                  if Z_Negative then
                     N := -N;
                  end if;
                  P_H := P_H - T;
               end;
            end;
         end;
      end if;

      declare
         T : constant Long_Float := With_Low_Word (P_L0 + P_H, 0);
      begin
         if not (abs T <= 1.0 and then abs P_H <= 8.0) then
            return;  --  Unreachable: p_h + p_l is now within [-0.5, 0.5], and |p_l| < 4.
         end if;
         declare
            U  : constant Long_Float := T * LG2_H;
            V  : constant Long_Float := (P_L0 - (T - P_H)) * LG2 + T * LG2_L;
            Z1 : constant Long_Float := U + V;
         begin
            if not (abs Z1 <= 1.0 and then abs U <= 1.0 and then abs V <= 1.0) then
               return;  --  Unreachable: z = (p_h + p_l) ln 2.
            end if;
            declare
               W   : constant Long_Float := V - (Z1 - U);
               TT  : constant Long_Float := Z1 * Z1;
            begin
               if not (TT in 0.0 .. 1.0 and then abs W <= 1.0) then
                  return;  --  Unreachable: |z| <= 1.
               end if;
               declare
                  E   : constant Long_Float := Exp_Poly (TT);
               begin
                  if not (abs E <= 1.0) then
                     return;  --  Unreachable: the polynomial is below 1/6 on [0, 1].
                  end if;
                  declare
                     T1b : constant Long_Float := Z1 - E;
                  begin
                     if not (T1b <= 1.0 and then T1b >= -2.0) then
                        return;  --  Unreachable: |z| <= ln 2 / 2 and |e| < 1/6.
                     end if;
                     declare
                        RR : constant Long_Float := Exp_Tail (Z1, T1b, W);
                     begin
                        if abs RR > 8.0 then
                           return;  --  Unreachable: |r| is about z**2 / 2.
                        end if;
                        declare
                           Z2 : constant Long_Float := One_Minus (RR, Z1);
                           JW : constant Unsigned_32 :=
                             High_Word (Z2) + Shift_Left (Unsigned_32'Mod (N), 20);
                        begin
                           --  (j >> 20) <= 0, arithmetically: a subnormal result, not asked
                           --  for.
                           if (JW and 16#8000_0000#) /= 0 or else Shift_Right (JW, 20) = 0
                             or else not High_Encodes_Finite (JW)
                           then
                              return;
                           end if;
                           R := With_High_Word (Z2, JW);
                           Ok := True;
                        end;
                     end;
                  end;
               end;
            end;
         end;
      end;
   end Exp2_Of;

   procedure Pow (X, Y : Long_Float; R : out Long_Float; Ok : out Boolean) is
      Hx : constant Unsigned_32 := High_Word (X);
      Lx : constant Unsigned_32 := Low_Word (X);
      Hy : constant Unsigned_32 := High_Word (Y);
      Ly : constant Unsigned_32 := Low_Word (Y);
      Iy : constant Unsigned_32 := Hy and 16#7FFF_FFFF#;
      Y_Negative : constant Boolean := (Hy and 16#8000_0000#) /= 0;
      Ix : Unsigned_32 := Hx and 16#7FFF_FFFF#;
      Ax : Long_Float := X;
      T1, T2 : Long_Float;
      N : Integer := 0;
      J : Unsigned_32;
      K : Natural range 0 .. 1;
   begin
      R := 1.0;
      Ok := True;

      --  x**0 = 1
      if (Iy or Ly) = 0 then
         return;
      end if;
      --  1**y = 1
      if Hx = 16#3FF0_0000# and then Lx = 0 then
         return;
      end if;
      --  (x is positive and finite, so neither NaN nor a negative base arises.)

      if Ly = 0 then
         if Iy = 16#3FF0_0000# then
            --  y is +-1
            if not Y_Negative then
               R := X;
            elsif X >= Tiny then
               R := 1.0 / X;
            else
               Ok := False;
            end if;
            return;
         end if;
         if Hy = 16#4000_0000# then
            --  y is 2
            R := X * X;
            return;
         end if;
         if Hy = 16#3FE0_0000# then
            --  y is 0.5 and x >= +0
            R := Sqrt (X);
            return;
         end if;
      end if;

      --  (x is not +-0, +-inf or +-1 here, so fdlibm's special values of x do not arise.)

      --  |y| >= 1024: outside what the solver uses. (fdlibm's own "|y| is huge" branch starts
      --  at 2**31; refusing from 1024 keeps every intermediate below the bounds checked here.)
      if Iy >= 16#4090_0000# then
         Ok := False;
         return;
      end if;

      if Ix < 16#0010_0000# then
         --  subnormal x
         Ax := Ax * TWO53;
         N := N - 53;
         Ix := High_Word (Ax) and 16#7FFF_FFFF#;
      end if;
      N := N + Integer (Shift_Right (Ix, 20) and 16#7FF#) - 16#3FF#;
      J := Ix and 16#000F_FFFF#;
      --  determine interval
      Ix := J or 16#3FF0_0000#;
      if J <= 16#3988E# then
         K := 0;
      elsif J < 16#BB67A# then
         K := 1;
      else
         K := 0;
         N := N + 1;
         Ix := Ix - 16#0010_0000#;
      end if;
      Ax := With_High_Word (Ax, Ix);
      if not (Ax in 0.5 .. 2.0) then
         Ok := False;  --  Unreachable: the high word just set puts ax in [sqrt(3)/2, sqrt(3)).
         return;
      end if;
      Log2_Of (Ax, K, N, T1, T2, Ok);
      if not Ok then
         return;
      end if;

      --  split y into y1 + y2 and compute (y1 + y2) * (t1 + t2)
      declare
         Y1 : constant Long_Float := With_Low_Word (Y, 0);
      begin
         if not (abs Y1 <= abs Y and then abs Y <= 1024.0) then
            Ok := False;  --  Unreachable: clearing low bits moves y towards zero.
            return;
         end if;
         declare
            P_L : constant Long_Float := (Y - Y1) * T1 + Y * T2;
            P_H : constant Long_Float := Y1 * T1;
         begin
            if not (abs P_L <= 4.0 and then abs P_H <= 2048.0) then
               --  y log2 x beyond 2048 overflows or underflows, which is not asked for;
               --  p_l is a rounding error.
               Ok := False;
               return;
            end if;
            Exp2_Of (P_L, P_H, R, Ok);
         end;
      end;
   end Pow;

   function Hypot (A, B : Real) return Long_Float is
      X : constant Long_Float := abs A;
      Y : constant Long_Float := abs B;
      M : constant Long_Float := (if X > Y then X else Y);
   begin
      if M = 0.0 then
         return M;
      end if;
      declare
         P : constant Long_Float := X / M;
         Q : constant Long_Float := Y / M;
      begin
         if not (P <= 1.0 and then Q <= 1.0) then
            --  Unreachable: both are at most M.
            return 2.0 ** 510;
         end if;
         declare
            S : constant Long_Float := P * P + Q * Q;
         begin
            if S > 2.0 then
               return 2.0 ** 510;  --  Unreachable, as above.
            end if;
            declare
               H : constant Long_Float := M * Sqrt (S);
            begin
               --  Unreachable: M <= Big and the root is at most 2.
               return (if H in 0.0 .. 2.0 ** 510 then H else 2.0 ** 510);
            end;
         end;
      end;
   end Hypot;

   function Min (A, B : Long_Float) return Long_Float is
   begin
      if A = 0.0 and then B = 0.0 and then Is_Negative_Zero (B) then
         return B;
      elsif A <= B then
         return A;
      else
         return B;
      end if;
   end Min;

   function Max (A, B : Long_Float) return Long_Float is
   begin
      if A = 0.0 and then B = 0.0 and then Is_Negative_Zero (A) then
         return B;
      elsif A >= B then
         return A;
      else
         return B;
      end if;
   end Max;

end Prima.Reproducible;
