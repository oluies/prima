--  Compressed sparse row matrices, as rust/prima-core/src/sparse.rs has them.
--
--  Row R (1-based) holds the entries Row_Ptr (R - 1) + 1 .. Row_Ptr (R) of Col_Idx and Values,
--  sorted by column. A construction that fails (a sum beyond Big, or an internal inconsistency
--  the checks below catch) returns a matrix with Row_Ptr (0) = 1, which is not Valid; callers
--  test Valid before use.
--
--  Valid requires the last row pointer to equal Nnz, so row pointers that stop short of the
--  entries (which would drop the entries after the last pointer) are rejected, as Rust's
--  from_csr rejects them.

package Prima.Sparse with SPARK_Mode => On is

   type Matrix (Rows, Cols, Nnz : Count) is record
      Row_Ptr : Count_Array (0 .. Rows);
      Col_Idx : Pos_Array (1 .. Nnz);
      Values  : Real_Array (1 .. Nnz);
   end record;

   --  The structure every operation relies on: row pointers that start at 0, end at Nnz and
   --  never decrease, and column indices in range.
   function Valid (A : Matrix) return Boolean is
     (A.Row_Ptr (0) = 0 and then A.Row_Ptr (A.Rows) = A.Nnz
      and then (for all R in 0 .. A.Rows => A.Row_Ptr (R) <= A.Nnz)
      and then (for all R in 1 .. A.Rows => A.Row_Ptr (R - 1) <= A.Row_Ptr (R))
      and then (for all K in 1 .. A.Nnz => A.Col_Idx (K) <= A.Cols));

   --  From (row, col, value) triplets in any order, as Scala's fromTriplets: sorted by row then
   --  column (stably, so duplicates are summed in input order), and an entry that sums to
   --  exactly zero dropped.
   --
   --  Duplicates whose sum leaves the range of Real are rejected: the result is not Valid.
   --  Scala and Rust reject a sum that is not finite; here the limit is Big, and it applies to
   --  every partial sum of a run of duplicates, not only to the last.
   function From_Triplets
     (Rows, Cols : Count; TR, TC : Pos_Array; TV : Real_Array) return Matrix
     with Pre => TR'First = 1 and then TC'First = 1 and then TV'First = 1
       and then TR'Last = TC'Last and then TR'Last = TV'Last and then TR'Last <= Max_Size
       and then (for all I in TR'Range => TR (I) <= Rows and then TC (I) <= Cols),
     Post => From_Triplets'Result.Rows = Rows and then From_Triplets'Result.Cols = Cols
       and then From_Triplets'Result.Nnz <= TR'Length;

   function Transpose (A : Matrix) return Matrix
     with Pre => Valid (A),
          Post => Transpose'Result.Rows = A.Cols and then Transpose'Result.Cols = A.Rows
            and then Transpose'Result.Nnz <= A.Nnz;

   --  Out := A * X, each row summed in column order.
   procedure Multiply (A : Matrix; X : Real_Array; Result : out Real_Array; Ok : out Boolean)
     with Pre => Valid (A) and then X'First = 1 and then X'Last = A.Cols
       and then Result'First = 1 and then Result'Last = A.Rows;

   --  Largest absolute value in row R.
   function Row_Max_Abs (A : Matrix; R : Pos) return Real
     with Pre => Valid (A) and then R <= A.Rows,
          Post => Row_Max_Abs'Result >= 0.0;

   --  sum |a|**Alpha over row R, for Pock-Chambolle scaling.
   procedure Row_Abs_Pow_Sum
     (A : Matrix; R : Pos; Alpha : Real; S : out Real; Ok : out Boolean)
     with Pre => Valid (A) and then R <= A.Rows;

   --  A := diag (Row_Scale) * A * diag (Col_Scale), each value as (v * rs) * cs.
   procedure Scale_By
     (A : in out Matrix; Row_Scale, Col_Scale : Real_Array; Ok : out Boolean)
     with Pre => Valid (A) and then Row_Scale'First = 1 and then Row_Scale'Last = A.Rows
       and then Col_Scale'First = 1 and then Col_Scale'Last = A.Cols,
     Post => Valid (A);

   --  Largest absolute row sum.
   procedure Norm_Inf (A : Matrix; Result : out Real; Ok : out Boolean)
     with Pre => Valid (A), Post => (if Ok then Result >= 0.0);

   --  sqrt (||A||_1 ||A||_inf), an upper bound on the spectral norm.
   procedure Spectral_Norm_Bound (A : Matrix; Result : out Real; Ok : out Boolean)
     with Pre => Valid (A), Post => (if Ok then Result >= 0.0);

   --  Euclidean norm of each row and of each column, as max * ||v / max||.
   procedure Row_Norms (A : Matrix; Result : out Real_Array; Ok : out Boolean)
     with Pre => Valid (A) and then Result'First = 1 and then Result'Last = A.Rows,
          Post => (for all R in Result'Range => Result (R) >= 0.0);
   procedure Column_Norms (A : Matrix; Result : out Real_Array; Ok : out Boolean)
     with Pre => Valid (A) and then Result'First = 1 and then Result'Last = A.Cols,
          Post => (for all C in Result'Range => Result (C) >= 0.0);

end Prima.Sparse;
