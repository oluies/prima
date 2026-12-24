with Prima.Arith; use Prima.Arith;
with Prima.Reproducible;

package body Prima.Sparse with SPARK_Mode => On is

   type Nat_Array is array (Natural range <>) of Natural;

   --  The matrix of the first NZ merged entries, with row pointers from the per-row counts;
   --  not Valid if Bad, or if the counts do not add up.
   function Assemble
     (Rows, Cols, NZ : Count; Out_C : Pos_Array; Out_V : Real_Array; Per_Row : Nat_Array;
      Bad : Boolean) return Matrix
     with Pre => Out_C'First = 1 and then Out_V'First = 1 and then NZ <= Out_C'Last
       and then NZ <= Out_V'Last and then Per_Row'First = 1 and then Per_Row'Last = Rows,
     Post => Assemble'Result.Rows = Rows and then Assemble'Result.Cols = Cols
       and then Assemble'Result.Nnz = NZ
   is
      Broken : Boolean := Bad;
   begin
      return M : Matrix (Rows, Cols, NZ) do
         M.Col_Idx := Out_C (1 .. NZ);
         M.Values := Out_V (1 .. NZ);
         M.Row_Ptr := [others => 0];
         for R in 1 .. Rows loop
            if Per_Row (R) <= NZ and then M.Row_Ptr (R - 1) <= NZ - Per_Row (R) then
               M.Row_Ptr (R) := M.Row_Ptr (R - 1) + Per_Row (R);
            else
               Broken := True;
            end if;
         end loop;
         if Broken or else M.Row_Ptr (Rows) /= NZ
           or else (for some X of M.Col_Idx => X > Cols)
         then
            M.Row_Ptr (0) := 1;
         end if;
      end return;
   end Assemble;

   function From_Triplets
     (Rows, Cols : Count; TR, TC : Pos_Array; TV : Real_Array) return Matrix
   is
      K : constant Count := TR'Length;
      --  Two stable counting sorts: by column, then by row, give row-major order with ties
      --  in input order.
      By_Col : Pos_Array (1 .. K) := [others => 1];
      Sorted : Pos_Array (1 .. K) := [others => 1];
      Next_C : Nat_Array (0 .. Cols) := [others => 0];
      Next_R : Nat_Array (0 .. Rows) := [others => 0];
      Out_C  : Pos_Array (1 .. K) := [others => 1];
      Out_V  : Real_Array (1 .. K) := [others => 0.0];
      Per_Row : Nat_Array (1 .. Rows) := [others => 0];
      NZ   : Count := 0;
      Bad  : Boolean := False;
      Ok   : Boolean := True;
   begin
      --  Counts, then first free slot, per column.
      for I in 1 .. K loop
         if Next_C (TC (I)) < K then
            Next_C (TC (I)) := Next_C (TC (I)) + 1;
         else
            Bad := True;
         end if;
      end loop;
      declare
         Start : Natural := 1;
      begin
         for C in 1 .. Cols loop
            if Start <= K + 1 and then Next_C (C) <= K then
               declare
                  N : constant Natural := Next_C (C);
               begin
                  Next_C (C) := Start;
                  Start := Start + N;
               end;
            else
               Bad := True;
            end if;
         end loop;
      end;
      for I in 1 .. K loop
         if Next_C (TC (I)) in 1 .. K then
            By_Col (Next_C (TC (I))) := I;
            Next_C (TC (I)) := Next_C (TC (I)) + 1;
         else
            Bad := True;
         end if;
      end loop;

      --  The same by row, reading in column order.
      for I in 1 .. K loop
         if Next_R (TR (I)) < K then
            Next_R (TR (I)) := Next_R (TR (I)) + 1;
         else
            Bad := True;
         end if;
      end loop;
      declare
         Start : Natural := 1;
      begin
         for R in 1 .. Rows loop
            if Start <= K + 1 and then Next_R (R) <= K then
               declare
                  N : constant Natural := Next_R (R);
               begin
                  Next_R (R) := Start;
                  Start := Start + N;
               end;
            else
               Bad := True;
            end if;
         end loop;
      end;
      for P in 1 .. K loop
         declare
            I : constant Pos := By_Col (P);
         begin
            if I <= K and then Next_R (TR (I)) in 1 .. K then
               Sorted (Next_R (TR (I))) := I;
               Next_R (TR (I)) := Next_R (TR (I)) + 1;
            else
               Bad := True;
            end if;
         end;
      end loop;

      --  Sum each run of equal (row, column) in order; keep what is not exactly zero.
      declare
         P : Positive := 1;
      begin
         while P <= K loop
            pragma Loop_Invariant (NZ < P);
            pragma Loop_Variant (Increases => P);
            declare
               I : constant Pos := Sorted (P);
               R : Pos;
               C : Pos;
               V : Real;
               Q : Positive := P + 1;
            begin
               if I <= K then
                  R := TR (I);
                  C := TC (I);
                  V := TV (I);
                  while Q <= K loop
                     pragma Loop_Invariant (Q > P);
                     pragma Loop_Variant (Increases => Q);
                     declare
                        J : constant Pos := Sorted (Q);
                     begin
                        exit when J > K or else TR (J) /= R or else TC (J) /= C;
                        --  Each entry is a Real, but the sum of duplicates can leave the
                        --  range: Add then clears Ok, and the matrix returned is not Valid.
                        Add (V, TV (J), Ok);
                        Q := Q + 1;
                     end;
                  end loop;
                  if V /= 0.0 then
                     NZ := NZ + 1;
                     Out_C (NZ) := C;
                     Out_V (NZ) := V;
                     if Per_Row (R) < K then
                        Per_Row (R) := Per_Row (R) + 1;
                     else
                        Bad := True;
                     end if;
                  end if;
               else
                  Bad := True;
               end if;
               P := Q;
            end;
         end loop;
      end;

      return Assemble (Rows, Cols, NZ, Out_C, Out_V, Per_Row, Bad or else not Ok);
   end From_Triplets;

   function Transpose (A : Matrix) return Matrix is
      TR : constant Pos_Array (1 .. A.Nnz) := A.Col_Idx;
      TC : Pos_Array (1 .. A.Nnz) := [others => 1];
   begin
      --  Entry (r, c) becomes (c, r); From_Triplets sorts them. (A non-empty matrix has a row,
      --  so the initial 1 is a row index.)
      pragma Assert (if A.Nnz > 0 then A.Rows >= 1);
      for R in 1 .. A.Rows loop
         pragma Loop_Invariant (for all J in TC'Range => TC (J) <= A.Rows);
         for K in A.Row_Ptr (R - 1) + 1 .. A.Row_Ptr (R) loop
            pragma Loop_Invariant (for all J in TC'Range => TC (J) <= A.Rows);
            TC (K) := R;
         end loop;
      end loop;
      return From_Triplets (A.Cols, A.Rows, TR, TC, A.Values);
   end Transpose;

   procedure Multiply (A : Matrix; X : Real_Array; Result : out Real_Array; Ok : out Boolean) is
   begin
      Ok := True;
      Result := [others => 0.0];
      for R in 1 .. A.Rows loop
         declare
            S : Real := 0.0;
         begin
            for K in A.Row_Ptr (R - 1) + 1 .. A.Row_Ptr (R) loop
               Add (S, A.Values (K) * X (A.Col_Idx (K)), Ok);
            end loop;
            Result (R) := S;
         end;
      end loop;
   end Multiply;

   function Row_Max_Abs (A : Matrix; R : Pos) return Real is
      M : Real := 0.0;
   begin
      for K in A.Row_Ptr (R - 1) + 1 .. A.Row_Ptr (R) loop
         pragma Loop_Invariant (M >= 0.0);
         if abs A.Values (K) > M then
            M := abs A.Values (K);
         end if;
      end loop;
      return M;
   end Row_Max_Abs;

   procedure Row_Abs_Pow_Sum
     (A : Matrix; R : Pos; Alpha : Real; S : out Real; Ok : out Boolean)
   is
      T : Long_Float;
      Pow_Ok : Boolean;
   begin
      S := 0.0;
      Ok := True;
      for K in A.Row_Ptr (R - 1) + 1 .. A.Row_Ptr (R) loop
         if A.Values (K) /= 0.0 then
            Reproducible.Pow (abs A.Values (K), Alpha, T, Pow_Ok);
            if Pow_Ok and then abs T <= Big then
               Add (S, T, Ok);
            else
               Ok := False;
            end if;
         elsif Alpha > 0.0 then
            --  pow (0, alpha) = 0 for alpha > 0: nothing to add.
            null;
         else
            --  pow (0, 0) = 1; pow (0, alpha < 0) is infinite.
            Ok := False;
         end if;
      end loop;
   end Row_Abs_Pow_Sum;

   procedure Scale_By
     (A : in out Matrix; Row_Scale, Col_Scale : Real_Array; Ok : out Boolean)
   is
   begin
      Ok := True;
      for R in 1 .. A.Rows loop
         pragma Loop_Invariant (Valid (A));
         for P in A.Row_Ptr (R - 1) + 1 .. A.Row_Ptr (R) loop
            pragma Loop_Invariant (Valid (A));
            declare
               --  (v * rs) * cs, the partial product checked.
               V : Real := 0.0;
            begin
               Store (V, Product (A.Values (P), Row_Scale (R)), Ok);
               Store (A.Values (P), Product (V, Col_Scale (A.Col_Idx (P))), Ok);
            end;
         end loop;
      end loop;
   end Scale_By;

   procedure Norm_Inf (A : Matrix; Result : out Real; Ok : out Boolean) is
   begin
      Result := 0.0;
      Ok := True;
      for R in 1 .. A.Rows loop
         pragma Loop_Invariant (Result >= 0.0);
         declare
            S : Real := 0.0;
         begin
            for K in A.Row_Ptr (R - 1) + 1 .. A.Row_Ptr (R) loop
               Add (S, abs A.Values (K), Ok);
            end loop;
            if S > Result then
               Result := S;
            end if;
         end;
      end loop;
   end Norm_Inf;

   procedure Spectral_Norm_Bound (A : Matrix; Result : out Real; Ok : out Boolean) is
      T : constant Matrix := Transpose (A);
      N1, NI : Real;
      Ok1, Ok2 : Boolean;
   begin
      Result := 0.0;
      if not Valid (T) then
         Ok := False;
         return;
      end if;
      Norm_Inf (T, N1, Ok1);
      Norm_Inf (A, NI, Ok2);
      Ok := Ok1 and then Ok2;
      if Ok then
         declare
            S : constant Long_Float := Reproducible.Sqrt (Product (N1, NI));
         begin
            Store (Result, S, Ok);
         end;
      end if;
   end Spectral_Norm_Bound;

   procedure Row_Norms (A : Matrix; Result : out Real_Array; Ok : out Boolean) is
   begin
      Result := [others => 0.0];
      Ok := True;
      for R in 1 .. A.Rows loop
         pragma Loop_Invariant (for all I in Result'Range => Result (I) >= 0.0);
         declare
            Mx : constant Real := Row_Max_Abs (A, R);
            S  : Real := 0.0;
         begin
            if Mx > 0.0 then
               for K in A.Row_Ptr (R - 1) + 1 .. A.Row_Ptr (R) loop
                  pragma Loop_Invariant (S >= 0.0);
                  if abs A.Values (K) <= Mx then
                     declare
                        T : constant Long_Float := Ratio (A.Values (K), Mx);
                     begin
                        Add (S, T * T, Ok);
                     end;
                  else
                     Ok := False;  --  Unreachable: Mx is the row's largest magnitude.
                  end if;
               end loop;
               declare
                  N : constant Long_Float := Mx * Reproducible.Sqrt (S);
               begin
                  if N in 0.0 .. Big then
                     Result (R) := N;
                  else
                     Ok := False;
                  end if;
               end;
            end if;
         end;
      end loop;
   end Row_Norms;

   procedure Column_Norms (A : Matrix; Result : out Real_Array; Ok : out Boolean) is
      Maxima : Real_Array (1 .. A.Cols) := [others => 0.0];
      Acc    : Real_Array (1 .. A.Cols) := [others => 0.0];
   begin
      Result := [others => 0.0];
      Ok := True;
      for K in 1 .. A.Nnz loop
         pragma Loop_Invariant (for all C in Maxima'Range => Maxima (C) >= 0.0);
         if abs A.Values (K) > Maxima (A.Col_Idx (K)) then
            Maxima (A.Col_Idx (K)) := abs A.Values (K);
         end if;
      end loop;
      for K in 1 .. A.Nnz loop
         pragma Loop_Invariant (for all C in Acc'Range => Acc (C) >= 0.0);
         declare
            C  : constant Pos := A.Col_Idx (K);
            Mx : constant Real := Maxima (C);
         begin
            if Mx > 0.0 then
               if abs A.Values (K) <= Mx then
                  declare
                     T : constant Long_Float := Ratio (A.Values (K), Mx);
                     S : Real := Acc (C);
                  begin
                     Add (S, T * T, Ok);
                     Acc (C) := (if S >= 0.0 then S else 0.0);
                  end;
               else
                  Ok := False;  --  Unreachable: Mx is the column's largest magnitude.
               end if;
            end if;
         end;
      end loop;
      for C in 1 .. A.Cols loop
         pragma Loop_Invariant (for all I in Result'Range => Result (I) >= 0.0);
         if Maxima (C) > 0.0 then
            declare
               N : constant Long_Float := Maxima (C) * Reproducible.Sqrt (Acc (C));
            begin
               if N in 0.0 .. Big then
                  Result (C) := N;
               else
                  Ok := False;
               end if;
            end;
         end if;
      end loop;
   end Column_Norms;

end Prima.Sparse;
