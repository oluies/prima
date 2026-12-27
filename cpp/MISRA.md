# MISRA C++:2023 compliance record

This records how the C++ port of Prima's core (`src/`, `src/include/prima/`) stands against each
guideline of MISRA C++:2023, *Guidelines for the use of C++17 in critical systems*: which tool
and check enforces it, or how it was reviewed by hand, or why the code deviates.

What this is not:

- **Not a certified compliance claim.** No qualified MISRA checker was run. The open tools used
  here (clang-tidy, the compilers' warnings, cppcheck, the sanitizers) were not designed against
  MISRA C++:2023 and cover only part of it, often only part of a rule. Where a row names a check,
  the check catches the common forms of a violation, not necessarily every form the rule means.
- **Not the standard.** Each summary below is a one-line paraphrase, written for this record, of
  what a guideline is about. It is not MISRA's wording and is no substitute for it; the rule text,
  amplification, rationale and exceptions are in the standard. The numbering and categories here
  follow the published guideline headings and should be checked against a licensed copy before
  this record is relied on.
- **Not about HiGHS.** The optional backend, `src/highs.cpp`, passes the same tools, but it calls a
  C library that is not written to MISRA, through the `void *` handles of its interface.
- **Not about the tests.** `test/` and `third_party/` (Catch2, nlohmann/json) are outside the
  scope. The test code uses exceptions, C I/O for zlib, `memcpy` and Catch2's macros freely.

## How it is enforced

| Tool | Version | Command | Fails on |
| --- | --- | --- | --- |
| clang-tidy, with `.clang-tidy` (DuckDB's checks plus MISRA-oriented ones) | 23.1.8 (PyPI) | `make tidy-check` | any diagnostic (`WarningsAsErrors: '*'`), in library sources and their headers |
| The compiler, with `-Wall -Wextra -Wpedantic -Werror` and, on the library, `-Wconversion -Wsign-conversion -Wshadow -Wold-style-cast -Wcast-qual -Wundef -Wdouble-promotion -Wimplicit-fallthrough -Wnon-virtual-dtor -Woverloaded-virtual -Wzero-as-null-pointer-constant -Wmissing-declarations -Wunreachable-code`, `-std=c++17` without extensions, `-fno-exceptions` | Clang and GCC | `make release`, `make relassert` | any warning |
| cppcheck, ordinary checks (`--enable=all --inconclusive`) | 2.23.0 locally, Ubuntu's in CI | `make cppcheck` | any finding |
| AddressSanitizer and UndefinedBehaviorSanitizer over the whole test suite | with the compiler | `make unittest`, `make relassert` and `build/relassert/test/run` | any report (`-fno-sanitize-recover=all`) |

cppcheck's `misra` addon is not used: it implements MISRA **C** 2012, whose rules do not carry
over to C++. clang-tidy's static analyzer (`clang-analyzer-*`) is on. In the tables, "clang-tidy"
names checks from `.clang-tidy`; "compiler" names warning flags above; "manual" means the rule
was checked by reading the code, and says what was looked for; "not used" means the feature the
rule governs does not appear in the library, which was confirmed by searching the sources.

The code is shaped for the guidelines rather than checked after the fact: no exceptions (the
library is compiled with `-fno-exceptions`; failures come back as `Status` or `Expected<T>`),
fixed-width integer types for bit work, every implicit conversion warned about, braces on every
body, every `if ... else if` ended by `else`, scoped enumerations with an explicit underlying
type, no recursion, no raw `new` or `delete`, no macros beyond include guards, `const` wherever a
value does not change, and `[[nodiscard]]` on every function whose result means something.

## Deviations

| Id | Guideline | Category | Where | Rationale |
| --- | --- | --- | --- | --- |
| D1 | Rule 21.6.1, dynamic memory should not be used | Advisory | throughout: `std::vector`, `std::string`, `std::optional`, `std::unordered_map` | Problem sizes are known only at run time, and a solver for arbitrary LPs cannot bound them statically. All dynamic memory is owned by standard containers (rule 21.6.2 holds: nothing is allocated or freed by hand). Allocation failure is not recoverable inside the library: built with `-fno-exceptions`, a failed allocation terminates the program rather than throwing. |
| D2 | Rule 24.5.2, `memcpy`, `memmove` and `memcmp` shall not be used | Required | `src/reproducible.cpp`, `Bits` and `FromBits` only | fdlibm's `pow` works on the two 32-bit words of a double. C++17 has no `std::bit_cast`, and the alternatives are worse: `reinterpret_cast` (rule 8.2.5, and undefined behaviour by aliasing) or a union (rule 12.3.1, and undefined behaviour in C++). `std::memcpy` between a `double` and a `std::uint64_t`, whose sizes are `static_assert`ed equal, is the defined way. The two call sites are the only uses; moving to C++20 would replace them with `std::bit_cast`. |
| D3 | Rule 18.5.2, program-terminating functions should not be used | Advisory | `src/assert.cpp`, `Require` | Internal preconditions (vector lengths the library's own callers fix) are checked in debug and relassert builds and abort when broken, as DuckDB's `D_ASSERT` does. A broken internal contract leaves no state worth returning to. Release builds compile the checks to nothing. Input from a caller never reaches `std::abort`: it is checked and reported through `Status` or `Expected`. |
| D4 | Rule 8.0.1, parentheses should make the meaning of an expression explicit | Advisory | arithmetic in `src/reproducible.cpp`, `src/pdhg.cpp`, `src/kkt.cpp` and others | Operands of `&&`, `||` and comparisons are parenthesised throughout. Mixed `*` and `+` are written as fdlibm and the Rust port write them, without extra parentheses, so that each expression can be compared with its source line by line. Precedence fixes the evaluation order either way, and the bit-for-bit fixtures check that the order is the reference's. |

## Directives

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Dir 0.3.1 | Advisory | Use floating-point arithmetic with care | manual: the whole numeric design. IEEE double in source order, `-ffp-contract=off -fno-fast-math` on every target, fdlibm `pow` and a scaled `hypot` instead of the platform's, Java's NaN-aware `min`/`max`, NaN-refusing comparisons (`!(v > 0.0)`) where a certificate is accepted. The conformance fixtures check the result bit for bit. |
| Dir 0.3.2 | Required | Do not call a function in breach of its preconditions | manual, with `Require` checks in debug and relassert builds; public entry points check their input (`CheckShape`, `PdhgParams::Check`, warm-start lengths) and return a `Status` |
| Dir 5.7.2 | Advisory | No commented-out code | manual: comments were read for code; none |
| Dir 15.8.1 | Required | User-provided copy and move assignment handle self-assignment | not used: no user-provided copy or move assignment (all defaulted); clang-tidy `bugprone-unhandled-self-assignment`, `cert-oop54-cpp` |

## Rules

### 0 Language independent issues

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 0.0.1 | Required | No unreachable statements | compiler `-Wunreachable-code` (Clang); clang-tidy `clang-analyzer-deadcode.*`; manual |
| Rule 0.0.2 | Advisory | Controlling expressions should not be invariant | cppcheck `knownConditionTrueFalse` (it found fdlibm's redundant `ix >= 0x3ff00000`, removed); compiler `-Wtautological-*` (Clang) |
| Rule 0.1.1 | Advisory | No needless writes to local objects | clang-tidy `clang-analyzer-deadcode.DeadStores`; cppcheck `redundantAssignment`, `redundantInitialization`, `unreadVariable` |
| Rule 0.1.2 | Required | Use the value a function returns | `[[nodiscard]]` on `Status`, `Expected<T>` and every value-returning function (clang-tidy `modernize-use-nodiscard`), with the compiler's `-Wunused-result`; clang-tidy `bugprone-unused-return-value`; the one deliberate discard is a cast to `void` |
| Rule 0.2.1 | Advisory | Use variables with limited visibility | compiler `-Wunused-variable`, `-Wunused-but-set-variable`; cppcheck `unusedVariable` |
| Rule 0.2.2 | Required | Use every named parameter | compiler `-Wunused-parameter`; clang-tidy `misc-unused-parameters` |
| Rule 0.2.3 | Advisory | Use types with limited visibility | compiler `-Wunused-local-typedef`; manual |
| Rule 0.2.4 | Advisory | Use functions with limited visibility | compiler `-Wunused-function` (anonymous-namespace functions); cppcheck `unusedFunction` is suppressed because it reports the public API, which the library's users call |

### 4 General principles

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 4.1.1 | Required | Conform to ISO C++17 | `-std=c++17` with `CMAKE_CXX_EXTENSIONS OFF`, `-Wpedantic -Werror`, two compilers |
| Rule 4.1.2 | Advisory | Avoid deprecated features | compiler `-Wdeprecated` (in `-Wall`/`-Wextra` for the common cases); clang-tidy `modernize-deprecated-headers` |
| Rule 4.1.3 | Required | No undefined or critical unspecified behaviour | UBSan and ASan over the full test suite in debug and relassert; clang-tidy `clang-analyzer-core.*`; manual: fdlibm's signed shifts and signed-overflowing additions were rewritten as unsigned word arithmetic, and the signed view of a word is computed arithmetically, not by an implementation-defined conversion |
| Rule 4.6.1 | Required | Sequence operations on one memory location properly | compiler `-Wunsequenced` (Clang), `-Wsequence-point` (GCC), both in `-Wall` |

### 5 Lexical conventions

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 5.0.1 | Advisory | No trigraph-like sequences | compiler `-Wtrigraphs` (in `-Wall`); manual |
| Rule 5.7.1 | Required | No `/*` inside a `/* */` comment | compiler `-Wcomment` (in `-Wall`); the library uses `//` comments only |
| Rule 5.7.3 | Required | No line splicing in `//` comments | compiler `-Wcomment` |
| Rule 5.10.1 | Required | Identifiers take a permitted form (not reserved names) | clang-tidy `bugprone-reserved-identifier`, `cert-dcl37-c`, `cert-dcl51-cpp` |
| Rule 5.13.1 | Required | Backslashes in literals form only defined escapes | compiler (unknown escapes warn by default); manual: only `\n` is used |
| Rule 5.13.2 | Required | Terminate octal and hex escapes and UCNs | not used: no such escapes |
| Rule 5.13.3 | Required | No octal constants | manual: the sources were searched for literals with a leading zero; none |
| Rule 5.13.4 | Required | Suffix unsigned literals with `U` | manual: every unsigned literal carries `U`; `-Wsign-conversion` catches a signed literal converted to unsigned |
| Rule 5.13.5 | Required | Upper-case literal suffixes (no lower-case `l`) | clang-tidy `readability-uppercase-literal-suffix`, `hicpp-uppercase-literal-suffix` |
| Rule 5.13.6 | Required | A `long long` literal uses `LL`, not one `L` | not used: no `long` literals; clang-tidy `readability-uppercase-literal-suffix` |
| Rule 5.13.7 | Required | Do not concatenate strings with different encoding prefixes | not used: no prefixed string literals |

### 6 Basic concepts

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 6.0.1 | Required | Block-scope declarations are not visually ambiguous | compiler `-Wvexing-parse` (Clang, default); manual |
| Rule 6.0.2 | Advisory | Give external arrays an explicit size | not used: no arrays |
| Rule 6.0.3 | Advisory | Only `main`, namespaces and `extern "C"` in the global namespace | manual: every declaration is in namespace `prima`; clang-tidy `misc-use-internal-linkage` |
| Rule 6.0.4 | Required | `main` names only the global `main` | not used: the library has no `main` |
| Rule 6.2.1 | Required | Keep the one-definition rule | clang-tidy `misc-definitions-in-headers`; the linker; manual |
| Rule 6.2.2 | Required | Declarations of an entity have the same type | the compiler and linker; clang-tidy `readability-redundant-declaration` |
| Rule 6.2.3 | Required | Implement an entity in one place only | manual: each function has one definition file |
| Rule 6.2.4 | Required | Headers do not define non-inline external functions or objects | clang-tidy `misc-definitions-in-headers` |
| Rule 6.4.1 | Required | Inner declarations do not hide outer ones | compiler `-Wshadow` |
| Rule 6.4.2 | Required | Derived classes do not conceal inherited functions | not used: no inheritance; compiler `-Woverloaded-virtual` |
| Rule 6.4.3 | Required | Names in a dependent base are not found by unqualified lookup | not used: no inheritance |
| Rule 6.5.1 | Advisory | Declare externally linked entities in a header | compiler `-Wmissing-declarations` |
| Rule 6.5.2 | Advisory | Use internal linkage where it fits | clang-tidy `misc-use-internal-linkage`, `misc-use-anonymous-namespace`; helpers live in anonymous namespaces |
| Rule 6.7.1 | Required | No static local variables | manual: none |
| Rule 6.7.2 | Required | No global variables | clang-tidy `cppcoreguidelines-avoid-non-const-global-variables`; namespace-scope objects are all `constexpr` |
| Rule 6.8.1 | Required | No access to an object outside its lifetime | ASan (use-after-free, use-after-scope); clang-tidy `bugprone-dangling-handle`, `clang-analyzer-cplusplus.*` |
| Rule 6.8.2 | Mandatory | Do not return a reference or pointer to an automatic variable | compiler `-Wreturn-stack-address` (Clang) and `-Wreturn-local-addr` (GCC), on by default |
| Rule 6.8.3 | Required | Do not store an automatic object's address in a longer-lived object | clang-tidy `clang-analyzer-core.StackAddressEscape` |
| Rule 6.8.4 | Advisory | Ref-qualify member functions that return references to their object | manual: `Expected::Value`, `Expected::Message`, `Status::Message` and `PresolveResult`'s reference accessors are ref-qualified; a temporary yields a value or cannot be asked |
| Rule 6.9.1 | Required | Use the same type aliases in every declaration of an entity | manual |
| Rule 6.9.2 | Advisory | Avoid the names `int`, `long`, `unsigned` and the like | manual: the sources were searched; the library uses `std::int32_t`, `std::uint32_t`, `std::uint64_t` and `std::size_t` only; clang-tidy `google-runtime-int` for `long` and `short` |

### 7 Standard conversions

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 7.0.1 | Required | No conversion from `bool` | clang-tidy `readability-implicit-bool-conversion` |
| Rule 7.0.2 | Required | No conversion to `bool` | clang-tidy `readability-implicit-bool-conversion` (integer and pointer conditions disallowed) |
| Rule 7.0.3 | Required | Do not use a character's numeric value | clang-tidy `bugprone-signed-char-misuse`; manual: the MPS reader upper-cases through a lookup table, not character arithmetic, and compares characters only for equality |
| Rule 7.0.4 | Required | Use bitwise and shift operators on suitable operands | clang-tidy `hicpp-signed-bitwise`: every bitwise operation in the library is on `std::uint32_t` or `std::uint64_t` |
| Rule 7.0.5 | Required | Promotions and arithmetic conversions do not change signedness or type category | compiler `-Wconversion -Wsign-conversion -Wdouble-promotion` |
| Rule 7.0.6 | Required | Numeric assignments are appropriate (no narrowing) | compiler `-Wconversion -Wsign-conversion`; clang-tidy `bugprone-narrowing-conversions`, `cppcoreguidelines-narrowing-conversions`, `bugprone-misplaced-widening-cast` |
| Rule 7.11.1 | Required | `nullptr` is the only null-pointer constant | clang-tidy `modernize-use-nullptr`; compiler `-Wzero-as-null-pointer-constant` |
| Rule 7.11.2 | Required | Arrays passed as arguments do not decay to pointers | clang-tidy `cppcoreguidelines-pro-bounds-array-to-pointer-decay` |
| Rule 7.11.3 | Required | Function-to-pointer conversion only in suitable contexts | not used: no function pointers |

### 8 Expressions

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 8.0.1 | Advisory | Parenthesise to make meaning explicit | deviation D4 for arithmetic; logical and relational operands parenthesised (manual) |
| Rule 8.1.1 | Required | A non-transient lambda does not capture `this` implicitly | not used: the two lambdas (sort comparators) are transient and capture nothing |
| Rule 8.1.2 | Advisory | Non-transient lambdas capture explicitly | not used, as above |
| Rule 8.2.1 | Required | Cast from a virtual base only with `dynamic_cast` | not used: no inheritance |
| Rule 8.2.2 | Required | No C-style or functional-notation casts | clang-tidy `cppcoreguidelines-pro-type-cstyle-cast`; compiler `-Wold-style-cast`; manual for functional casts: none |
| Rule 8.2.3 | Required | Casts do not remove `const` or `volatile` | clang-tidy `cppcoreguidelines-pro-type-const-cast`; compiler `-Wcast-qual` |
| Rule 8.2.4 | Required | No casts between function pointers and other types | not used |
| Rule 8.2.5 | Required | No `reinterpret_cast` | clang-tidy `cppcoreguidelines-pro-type-reinterpret-cast` |
| Rule 8.2.6 | Required | No casts from integral, enumerated or `void *` types to pointers | not used; would need `reinterpret_cast`, which is checked |
| Rule 8.2.7 | Advisory | No casts from pointers to integral types | not used, as above |
| Rule 8.2.8 | Required | Pointer-to-integer casts only to `std::uintptr_t` or `std::intptr_t` | not used, as above |
| Rule 8.2.9 | Required | `typeid` is not applied to polymorphic expressions | not used: no `typeid` |
| Rule 8.2.10 | Required | No recursion, direct or indirect | clang-tidy `misc-no-recursion` |
| Rule 8.2.11 | Required | Arguments through an ellipsis have suitable types | not used: no variadic functions; clang-tidy `cppcoreguidelines-pro-type-vararg` |
| Rule 8.3.1 | Advisory | Unary minus is not applied to unsigned operands | manual: the one unary minus near word arithmetic (`ToSigned`) applies to a signed value |
| Rule 8.3.2 | Advisory | No unary plus | manual: none |
| Rule 8.7.1 | Required | Pointer arithmetic does not form an invalid pointer | clang-tidy `cppcoreguidelines-pro-bounds-pointer-arithmetic`, with one suppression: the end pointer `data() + size()` for `std::from_chars` in the MPS reader, which is one past the end and so valid; ASan |
| Rule 8.7.2 | Required | Pointer subtraction only within one array | not used |
| Rule 8.9.1 | Required | Relational operators on pointers only within one array | not used |
| Rule 8.14.1 | Advisory | No persistent side effects on the right of `&&` or `||` | manual: right-hand operands are comparisons, `std::isfinite`/`std::isnan` and an atomic load |
| Rule 8.18.1 | Mandatory | Do not copy an object onto an overlapping object | manual: the two `memcpy` calls copy between distinct locals |
| Rule 8.18.2 | Advisory | Do not use the result of an assignment | clang-tidy `bugprone-assignment-in-if-condition`; compiler `-Wparentheses` |
| Rule 8.19.1 | Advisory | No comma operator | manual: none |
| Rule 8.20.1 | Advisory | Unsigned operations on constants do not wrap | manual; compiler constant-overflow warnings |

### 9 Statements

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 9.2.1 | Required | An explicit type conversion is not an expression statement | clang-tidy `bugprone-unused-raii`; manual: the one cast statement is the cast to `void` that rule 0.1.2 prescribes for a discarded value |
| Rule 9.3.1 | Required | Bodies of loops and selections are compound statements | clang-tidy `readability-braces-around-statements` |
| Rule 9.4.1 | Required | Every `if ... else if` chain ends with `else` | manual: each chain was read; the ones with nothing to do carry an `else` with a comment |
| Rule 9.4.2 | Required | `switch` statements have the prescribed structure | compiler `-Wimplicit-fallthrough`; clang-tidy `bugprone-switch-missing-default-case`, `hicpp-multiway-paths-covered`; manual |
| Rule 9.5.1 | Advisory | Keep legacy `for` loops simple | manual: each loop has one counter, tested against a bound and stepped by one, not modified in the body; clang-tidy `cert-flp30-c` (no float counters), `bugprone-too-small-loop-variable` |
| Rule 9.5.2 | Required | A range-`for` initializer makes at most one call | manual |
| Rule 9.6.1 | Advisory | No `goto` | clang-tidy `cppcoreguidelines-avoid-goto`, `hicpp-avoid-goto` |
| Rule 9.6.2 | Required | `goto` targets a label in an enclosing block | not used, as 9.6.1 |
| Rule 9.6.3 | Required | `goto` jumps forward only | not used, as 9.6.1 |
| Rule 9.6.4 | Required | A `[[noreturn]]` function does not return | not used: no `[[noreturn]]` functions |
| Rule 9.6.5 | Required | A non-`void` function returns a value on every path | compiler `-Wreturn-type` (in `-Wall`, an error under `-Werror`) |

### 10 Declarations

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 10.0.1 | Advisory | One variable per declaration | clang-tidy `readability-isolate-declaration` |
| Rule 10.1.1 | Advisory | Const-qualify the targets of pointer and reference parameters where possible | clang-tidy `readability-non-const-parameter`, `misc-const-correctness` (locals); manual for reference parameters |
| Rule 10.1.2 | Required | Use `volatile` appropriately | not used: no `volatile` |
| Rule 10.2.1 | Required | Enumerations have an explicit underlying type | manual: every enumeration is `: std::uint8_t` |
| Rule 10.2.2 | Advisory | No unscoped enumerations | clang-tidy `cppcoreguidelines-use-enum-class`; every enumeration is `enum class` |
| Rule 10.2.3 | Required | Do not use the numeric value of an unscoped enumeration without a fixed type | not used: no unscoped enumerations |
| Rule 10.3.1 | Advisory | No unnamed namespaces in headers | clang-tidy `google-build-namespaces` |
| Rule 10.4.1 | Required | No `asm` | clang-tidy `hicpp-no-assembler` |

### 11 Declarators

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 11.3.1 | Advisory | No variables of array type | clang-tidy `cppcoreguidelines-avoid-c-arrays`, `modernize-avoid-c-arrays` |
| Rule 11.3.2 | Advisory | At most two levels of pointer indirection | manual: at most one |
| Rule 11.6.1 | Advisory | Initialise every variable | clang-tidy `cppcoreguidelines-init-variables`, `cppcoreguidelines-pro-type-member-init`; cppcheck `uninitMemberVar`; every data member of a struct has a default initialiser, and every member of a class with a constructor is set in its initialiser list |
| Rule 11.6.2 | Mandatory | Do not read a value before it is set | compiler `-Wuninitialized` (in `-Wall`); clang-tidy `clang-analyzer-core.uninitialized.*`; cppcheck `uninitvar` |
| Rule 11.6.3 | Required | Implicit enumerator values are unique | manual: no explicit enumerator values, so all are distinct |

### 12 Classes (bit-fields and unions)

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 12.2.1 | Advisory | No bit-fields | not used |
| Rule 12.2.2 | Required | Bit-fields have a suitable type | not used |
| Rule 12.2.3 | Required | A signed named bit-field is wider than one bit | not used |
| Rule 12.3.1 | Required | No unions | not used (searched); clang-tidy `cppcoreguidelines-pro-type-union-access` |

### 13 Derived classes

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 13.1.1 | Advisory | No virtual inheritance | not used: no inheritance |
| Rule 13.1.2 | Required | A base is not both virtual and non-virtual in one hierarchy | not used |
| Rule 13.3.1 | Required | Use `virtual`, `override` and `final` appropriately | not used: no virtual functions; clang-tidy `modernize-use-override`, `cppcoreguidelines-explicit-virtual-functions` |
| Rule 13.3.2 | Required | Overrides keep the base's default arguments | not used |
| Rule 13.3.3 | Required | Parameters are unnamed or identically named in every declaration | clang-tidy `readability-inconsistent-declaration-parameter-name`, `readability-named-parameter` |
| Rule 13.3.4 | Required | Compare a pointer to virtual member function only with `nullptr` | not used |

### 14 Member access control

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 14.1.1 | Advisory | Data members are all private or all public | clang-tidy `misc-non-private-member-variables-in-classes` (classes with only public data allowed): the plain data types are structs of public fields, the others (`Status`, `Expected`, `LpBuilder`, `PresolveResult`, the solver) keep all data private |

### 15 Special member functions

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 15.0.1 | Required | Provide special member functions appropriately | clang-tidy `cppcoreguidelines-special-member-functions`; no class declares any special member function beyond constructors, so all of them are implicit |
| Rule 15.0.2 | Advisory | User-provided copy and move functions have the usual signatures | not used: none are user-provided |
| Rule 15.1.1 | Required | Do not use an object's dynamic type in its constructor or destructor | not used: no virtual functions; clang-tidy `clang-analyzer-optin.cplusplus.VirtualCall` |
| Rule 15.1.2 | Advisory | Constructors initialise their bases explicitly | not used: no bases |
| Rule 15.1.3 | Required | Single-argument constructors and conversion operators are `explicit` | clang-tidy `google-explicit-constructor`, `hicpp-explicit-conversions` |
| Rule 15.1.4 | Advisory | Initialise every data member before the object is usable | clang-tidy `cppcoreguidelines-pro-type-member-init`; compiler `-Wreorder` |
| Rule 15.1.5 | Required | An initializer-list constructor is the only constructor | not used: no initializer-list constructors |

### 16 Overloading

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 16.5.1 | Required | Do not overload `&&` or `||` | not used |
| Rule 16.5.2 | Required | Do not overload unary `&` | not used |
| Rule 16.6.1 | Advisory | Implement symmetrical operators as non-members | manual: `operator==` and `operator!=` on `SparseMatrix` are free functions |

### 17 Templates

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 17.8.1 | Required | Do not explicitly specialise function templates | not used |

### 18 Exception handling

The library is compiled with `-fno-exceptions`, so a `throw`, `try` or `catch` in it does not
compile. The rules about throwing and catching hold by construction; the policy is that failures
are values (`Status`, `Expected<T>`). A standard-library allocation failure cannot be thrown
through the library and terminates the program instead (deviation D1).

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 18.1.1 | Required | Exception objects are not pointers | compiler: no exceptions (`-fno-exceptions`) |
| Rule 18.1.2 | Required | An empty `throw` only inside a handler | compiler, as 18.1.1 |
| Rule 18.3.1 | Advisory | Have a handler for otherwise unhandled exceptions | not applicable to the library, which neither throws nor lets an exception through; a program using it decides |
| Rule 18.3.2 | Required | Catch class-type exceptions by reference | compiler, as 18.1.1; clang-tidy `misc-throw-by-value-catch-by-reference` |
| Rule 18.3.3 | Required | Function-try-block handlers of constructors and destructors do not use members | compiler, as 18.1.1 |
| Rule 18.4.1 | Required | Exception-unfriendly functions are `noexcept` | manual: move constructors, move assignments and destructors are all implicitly declared and so `noexcept` where their members' are (standard containers' are) |
| Rule 18.5.1 | Advisory | A `noexcept` function does not try to propagate an exception | compiler, as 18.1.1; clang-tidy `bugprone-exception-escape` |
| Rule 18.5.2 | Advisory | Avoid program-terminating functions | deviation D3 |

### 19 Preprocessing directives

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 19.0.1 | Required | A line starting with `#` is a valid directive | compiler |
| Rule 19.0.2 | Required | No function-like macros | clang-tidy `cppcoreguidelines-macro-usage`; the library defines no macros but its include guards |
| Rule 19.0.3 | Advisory | `#include` comes after only directives and comments | manual; clang-format groups the includes at the top |
| Rule 19.0.4 | Advisory | `#undef` only macros defined in the same file | not used: no `#undef` |
| Rule 19.1.1 | Required | Use the `defined` operator properly | manual: the one use, in `src/assert.cpp`, is `defined(NAME)` |
| Rule 19.1.2 | Required | `#else`, `#elif`, `#endif` in the file of their `#if` | compiler; manual |
| Rule 19.1.3 | Required | Identifiers in `#if` are defined before use | compiler `-Wundef` |
| Rule 19.2.1 | Required | Guard headers against repeated inclusion | manual: every header has an `#ifndef PRIMA_..._HPP` guard (not `#pragma once`, which rule 19.6.1 discourages) |
| Rule 19.2.2 | Required | `#include` is followed by `<file>` or `"file"` | compiler; manual |
| Rule 19.2.3 | Required | No `'`, `"`, `\`, `/*` or `//` in header names | manual |
| Rule 19.3.1 | Advisory | Avoid `#` and `##` | not used: no macros with operators |
| Rule 19.3.2 | Required | No `#` parameter immediately followed by `##` | not used |
| Rule 19.3.3 | Required | Mixed-use macro parameters are not further expanded | not used |
| Rule 19.3.4 | Required | Parenthesise macro arguments so they expand as meant | not used: no function-like macros; clang-tidy `bugprone-macro-parentheses` (re-enabled from DuckDB's list) |
| Rule 19.3.5 | Required | No directive-like tokens in macro arguments | not used |
| Rule 19.6.1 | Advisory | Avoid `#pragma` and `_Pragma` | manual: none in the library |

### 21 Language support library

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 21.2.1 | Required | Do not use `atof`, `atoi`, `atol`, `atoll` | clang-tidy `cert-err34-c`; numbers are parsed with `std::from_chars` |
| Rule 21.2.2 | Required | Do not use the C string-handling functions | manual: none (`strtod` was avoided for the same reason, and for its dependence on the locale) |
| Rule 21.2.3 | Required | Do not use `system` | clang-tidy `cert-env33-c` |
| Rule 21.2.4 | Required | Do not use `offsetof` | not used |
| Rule 21.6.1 | Advisory | Avoid dynamic memory | deviation D1 |
| Rule 21.6.2 | Required | Manage dynamic memory automatically | clang-tidy `cppcoreguidelines-owning-memory`, `cppcoreguidelines-no-malloc`; manual: no `new`, `delete`, `malloc` or `free` |
| Rule 21.6.3 | Required | No advanced memory management (placement new, explicit destructor calls) | not used |
| Rule 21.6.4 | Required | Define both sized and unsized global `operator delete`, or neither | not used: neither is defined |
| Rule 21.6.5 | Required | Do not delete a pointer to an incomplete type | not used; compiler `-Wdelete-incomplete` |
| Rule 21.10.1 | Required | Do not use `<cstdarg>` | clang-tidy `cppcoreguidelines-pro-type-vararg` |
| Rule 21.10.2 | Required | Do not use `<csetjmp>` | clang-tidy `cert-err52-cpp` |
| Rule 21.10.3 | Required | Do not use `<csignal>` facilities | manual: not included |

### 22 Diagnostics library

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 22.3.1 | Required | No `assert` on a constant expression | clang-tidy `misc-static-assert`; the library does not use `assert` (its checks are `Require`) |
| Rule 22.4.1 | Required | Only zero is assigned to `errno` | not used: `errno` is never written |

### 23 General utilities library

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 23.11.1 | Advisory | Avoid the raw-pointer constructors of `std::shared_ptr` and `std::unique_ptr` | not used: no smart pointers |

### 24 Strings library

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 24.5.1 | Required | Do not use `<cctype>` and `<cwctype>` | manual: the MPS reader classifies ASCII characters itself |
| Rule 24.5.2 | Required | Do not use `memcpy`, `memmove`, `memcmp` | deviation D2 |

### 25 Localization library

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 25.5.1 | Required | Do not call `setlocale` or `std::locale::global` | manual: neither is called; number parsing is locale-independent (`std::from_chars`) |
| Rule 25.5.2 | Mandatory | Treat pointers from `localeconv`, `getenv`, `setlocale`, `strerror` as pointing to const | not used |
| Rule 25.5.3 | Mandatory | Do not use such a pointer after a later call to the same function | not used |

### 26 Containers library

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 26.3.1 | Advisory | Do not use `std::vector<bool>` | manual: presolve's live/removed flags are a vector of a scoped enumeration |

### 28 Algorithms library

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 28.3.1 | Required | Predicates have no persistent side effects | manual: the one predicate, the triplet comparator, is a pure comparison |
| Rule 28.6.1 | Required | `std::move` takes a non-const lvalue | clang-tidy `performance-move-const-arg` |
| Rule 28.6.2 | Required | Forwarding references go with `std::forward` | not used: no forwarding references; clang-tidy `bugprone-move-forwarding-reference`, `cppcoreguidelines-missing-std-forward` |
| Rule 28.6.3 | Required | Do not use an object that may have been moved from | clang-tidy `bugprone-use-after-move`, `clang-analyzer-cplusplus.Move` |
| Rule 28.6.4 | Required | Use the results of `std::remove`, `std::remove_if`, `std::unique` and `empty` | clang-tidy `bugprone-unused-return-value`; `[[nodiscard]]` on the standard functions where the library implementation marks them |

### 30 Input/output library

| Guideline | Category | About | Enforced by |
| --- | --- | --- | --- |
| Rule 30.0.1 | Required | Do not use the C I/O functions | manual: none; the one output, in `Require`, uses `std::cerr` |
| Rule 30.0.2 | Required | Separate reads and writes on one stream by a positioning call | not used: the library opens no streams |

## What the tools do not cover

Rules marked "manual" or "not used" rely on review and on searching the sources, which a change
can silently break; a qualified checker would enforce them. Among the rules that have a check,
several are only partly covered: 7.0.5 and 7.0.6 by the compiler's conversion warnings, which see
implicit conversions but not every case the rules classify; 4.1.3 by sanitizers, which find
undefined behaviour only on paths the tests run; 0.1.2 through `[[nodiscard]]`, which depends on
the attribute being present. Treat this file as a map of where to look, not as evidence of
compliance.
