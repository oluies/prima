with Ada.Strings.Unbounded;
with Ada.Text_IO; use Ada.Text_IO;

package body Fixtures is

   --  GNATCOLL.JSON reads a number with Long_Float'Value, which GNAT rounds correctly, so
   --  each number in a fixture reads as the binary64 value Scala wrote out.
   function Num (V : JV) return Long_Float is
     (case Kind (V) is
         when JSON_Float_Type => Get_Long_Float (V),
         when JSON_Int_Type   => Long_Float (Long_Long_Integer'(Get (V))),
         when others          => raise Constraint_Error with "not a number");

   function Floats (V : JV) return Real_Array is
   begin
      return A : Real_Array (1 .. Len (V)) do
         for I in 1 .. Len (V) loop
            A (I) := Num (Item (V, I));
         end loop;
      end return;
   end Floats;

   function Bounds (V : JV; Null_As : Ext) return Ext_Array is
   begin
      return A : Ext_Array (1 .. Len (V)) do
         for I in 1 .. Len (V) loop
            if Kind (Item (V, I)) = JSON_Null_Type then
               A (I) := Null_As;
            else
               A (I) := Fin (Num (Item (V, I)));
            end if;
         end loop;
      end return;
   end Bounds;

   function Load (D : JV) return LP is
      Rows : constant Natural := Nat (F (D, "rows"));
      Cols : constant Natural := Nat (F (D, "cols"));
      Vals : constant JV := F (D, "values");
      Nnz  : constant Natural := Len (Vals);
   begin
      return P : LP (Cols, Rows, Nnz) do
         P.Objective := Floats (F (D, "objective"));
         P.Offset := Num (F (D, "objective_offset"));
         P.Rhs := Floats (F (D, "rhs"));
         P.Num_Eq := Nat (F (D, "num_equalities"));
         P.Lower := Bounds (F (D, "lower"), Minus_Infinity);
         P.Upper := Bounds (F (D, "upper"), Plus_Infinity);
         for R in 0 .. Rows loop
            P.A.Row_Ptr (R) := Nat (Item (F (D, "row_ptr"), R + 1));
         end loop;
         for K in 1 .. Nnz loop
            P.A.Col_Idx (K) := Nat (Item (F (D, "col_indices"), K)) + 1;
         end loop;
         P.A.Values := Floats (Vals);
      end return;
   end Load;

   function Read_File (Path : String) return JV is
      Text : Ada.Strings.Unbounded.Unbounded_String;
      File : File_Type;
   begin
      Open (File, In_File, Path);
      while not End_Of_File (File) loop
         Ada.Strings.Unbounded.Append (Text, Get_Line (File));
      end loop;
      Close (File);
      return Read (Text, Path);
   end Read_File;

end Fixtures;
