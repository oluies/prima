// Prima -- a first-order (restarted PDHG / PDLP) linear programming solver for the JVM.
//
// Layout mirrors the migration brief: a dependency-free numeric core, an effectful
// ZIO facade at the edge, and solver backends kept behind one interface so the
// modeling layer never names a solver.

ThisBuild / scalaVersion := "3.10.1"
// The Maven group. `io.github.oluies` is verified on Maven Central through the GitHub account,
// where `org.noaidi` would have needed DNS proof of noaidi.org. The packages match it:
// `io.github.oluies.prima` and below.
ThisBuild / organization := "io.github.oluies"
// No `version` here: sbt-dynver derives it from the nearest `v*` tag, and a build between
// tags gets a snapshot version naming the commit.
ThisBuild / homepage     := Some(url("https://github.com/oluies/prima"))
ThisBuild / licenses     := List("Apache-2.0" -> url("https://www.apache.org/licenses/LICENSE-2.0"))
ThisBuild / developers   := List(
  Developer("oluies", "Örjan Lundberg", "", url("https://github.com/oluies")),
)
ThisBuild / scmInfo      := Some(
  ScmInfo(url("https://github.com/oluies/prima"), "scm:git:https://github.com/oluies/prima.git"),
)

// Cyfra is published for Scala 3.6.4; 3.10.1 reads that TASTy fine -- a later
// compiler reading older TASTy is the supported direction -- and keeps the rest
// of the ecosystem (ZIO, MUnit) on well-supported ground. The `primaCyfra` CI
// step is what pins this: it is the only thing that compiles against those
// artifacts, so a TASTy version this compiler refused would fail there and
// nowhere else.
//
// -deprecation and -feature rather than the compiler's defaults, which report
// both only as a count: "there were 3 deprecation warnings; re-run with
// -deprecation for details". That is how five calls to a method the standard
// library documents as able to crash your program sat here as an unnamed number
// until a compiler bump raised the count. A warning nobody can act on without
// re-running the build is a warning nobody reads.
//
// -Werror is not set here; ci.yml adds it with a `set` command on the three gated
// steps of its `test` job, which the JDK matrix runs twice. Not on every step that
// compiles: the kernel-split and validation-report jobs invoke sbt without it, so this
// is where the gate is rather than a claim about coverage.
//
// What is written down below is only what has been measured, because the mechanism
// behind this has now had two wrong explanations in this file and both read as
// confidently as this one. On sbt 2.0.9, with an isolated cache:
//
//   cold server, `CI=true sbt`             sys.env.get("CI") == Some(true)
//   a server already running               the value it started with, whatever the
//                                          current client's environment says
//   server killed, fresh cache, CI unset   None
//
// So `sys.env` in a build file is not unreadable -- a cold server does inherit the
// client's environment, and CI cold-starts one per job, so an env-var gate would in
// fact have worked there. What it is not is *stable* across invocations: the server
// keeps the evaluation it loaded with, so the same command in the same directory
// answers differently depending on what started the server. A gate whose value depends
// on that is one nobody can reproduce, which is reason enough to pass the flag on the
// command line instead.
//
// The other half was self-inflicted, and is kept because the symptom reads exactly like
// a build defect: each `set ThisBuild / scalacOptions += "-Werror"` accumulates in that
// same long-lived server, and a session's worth had stacked up -- `show
// primaCore/Compile/scalacOptions` printed the flag fourteen times. `show` is the
// diagnostic; killing the server is the cure. A flag that is *on* when nothing asked
// for it fails builds rather than passing them, so the next person to meet it will be
// debugging a compile error with a misleading cause.
ThisBuild / scalacOptions ++= Seq("-deprecation", "-feature")

val munitVersion  = "1.3.7"
val zioVersion    = "2.1.28"
// Two lines, chosen by the JDK the build runs on. ojAlgo 58 is compiled for Java 22
// (class file 66) and cannot load on JDK 21, the floor of the CI matrix: every
// ojAlgo-backed suite and the JDK 21 validation report failed with
// UnsupportedClassVersionError on its update PR. So JDK 21 keeps 57.x and every later
// JDK takes the newest.
//
// Scala Steward runs on JDK 25 and so only ever sees, and bumps, the newest line. The
// 57.x line is moved by hand, and goes away when JDK 21 leaves the matrix. The oracle
// differs by JDK as a result, which the validation report already names per leg.
//
// Each line has its own val: Steward edits a version only where it stands as a plain
// string assigned to a name, and cannot bump one written inside the `if` below.
val ojalgoJdk21Version = "57.7.0"
val ojalgoJdk22Version = "58.2.0"
val ojalgoVersion =
  if sys.props("java.specification.version").toInt >= 22 then ojalgoJdk22Version
  else ojalgoJdk21Version
val scalajsDomVersion = "2.8.1"
val laminarVersion = "17.2.1"
val scalaJavaTimeVersion = "2.6.0"

// Note for CI and for anyone reading test output: under sbt 2 the `test` task is
// incremental and will happily report success having run nothing. Use `testFull`
// whenever the result is meant to prove anything.
lazy val commonSettings = Seq(
  libraryDependencies += "org.scalameta" %% "munit" % munitVersion % Test
)

// The numeric core: pure, immutable, zero third-party dependencies. Everything
// that could later be staged to a GPU or to hardware lives behind `Kernels`.
lazy val primaCore = project
  .in(file("modules/prima-core"))
  .settings(commonSettings)
  .settings(
    name := "prima-core",
    // `VectorKernels` uses `jdk.incubator.vector`. Scala compiles against an
    // incubator module with no flag, but the JVM does not resolve one at run
    // time without being told, so loading that class raises
    // `NoClassDefFoundError` otherwise. Only the *tests* fork a JVM here, and
    // only they load it -- `Pdhg.solve` constructs `ScalaKernels` -- so nothing
    // a downstream caller does needs this flag unless it asks for that backend.
    //
    // `Test / fork` is required for `javaOptions` to reach anything: without a
    // forked JVM sbt ignores them, and the suite would fail on a flag the build
    // appears to set.
    Test / fork := true,
    Test / javaOptions += "--add-modules=jdk.incubator.vector",
  )


// ---------------------------------------------------------------------------- Scala.js
//
// The same sources as `primaCore`, compiled to JavaScript. Not a `crossProject`: these
// projects point `unmanagedSourceDirectories` at the existing sources, so there is
// exactly one copy of the code and the JVM build is untouched.
//
// What has to be excluded is two backends: `kernels/VectorKernels.scala` uses
// `jdk.incubator.vector`, and `kernels/ParallelKernels.scala` uses threads. Both sit behind
// the `Kernels` trait with `ScalaKernels` as the fallback, and nothing inside `prima-core`
// constructs them -- a caller opts in -- so the linker would drop them anyway. They are
// excluded explicitly so that a future reference to one fails here rather than as a
// confusing link error.
//
// Nothing else needed changing. `Unsafe` is two `asInstanceOf` casts, and outside
// `ParallelKernels` there are no threads and no `Future`.
lazy val scalaJsSettings = Seq(
  // `%%%` is not available in the sbt 2 build of sbt-scalajs, so the platform suffix is
  // written out. `_sjs1_3` is exactly what `%%%` would have produced: Scala.js 1.x,
  // Scala 3.
  libraryDependencies += "org.scalameta" % s"munit_sjs1_3" % munitVersion % Test,
  // The JVM build fails a run that executed nothing; the JS build has the same hazard and
  // the same answer.
  Test / testOptions += Tests.Argument("+l"),
)

lazy val primaCoreJs = project
  .in(file("modules/prima-core-js"))
  .enablePlugins(ScalaJSPlugin)
  .settings(scalaJsSettings)
  .settings(
    name := "prima-core-js",
    // Published as `prima-core_sjs1_3`, beside the JVM `prima-core_3`, as Scala.js libraries are.
    moduleName := "prima-core",
    // The core's sources, plus this project's own for what the platform has to supply
    // differently: `PlatformPow`, since Scala.js has no `StrictMath`.
    Compile / unmanagedSourceDirectories := Seq(
      (primaCore / Compile / scalaSource).value,
      baseDirectory.value / "src" / "main" / "scala",
    ),
    Compile / unmanagedSources / excludeFilter :=
      HiddenFileFilter || "VectorKernels.scala" || "ParallelKernels.scala" || "PlatformPow.scala",
    // The same suites, run again on JavaScript. Linking proves the code compiles and that
    // no JVM-only class survives the reachability analysis; it says nothing about whether
    // the answers agree. These say that, and they are the reason this is cross-compilation
    // rather than a second build that happens to typecheck.
    Test / unmanagedSourceDirectories := Seq((primaCore / Test / scalaSource).value),
    // Only the SIMD suites, which name `jdk.incubator.vector`. They were split out of
    // `KernelsSuite.scala` for this: excluding that whole file took `ScalaKernelsSuite` and
    // `Float32KernelsSuite` with it, which is the kernel contract itself -- and the float32
    // path is the code most likely to differ on a platform where `Float` arithmetic goes
    // through `Math.fround`, so it is the last thing that should have been dropped from a
    // run whose stated purpose is whether the answers agree.
    //
    // `ParallelKernelsSuite` is out for the same reason: its backend is not in this build.
    Test / unmanagedSources / excludeFilter :=
      HiddenFileFilter || "VectorKernelsSuite.scala" || "ParallelKernelsSuite.scala",
  )


lazy val primaModelJs = project
  .in(file("modules/prima-model-js"))
  .enablePlugins(ScalaJSPlugin)
  .dependsOn(primaCoreJs)
  .settings(scalaJsSettings)
  .settings(
    name := "prima-model-js",
    // Published as `prima-model_sjs1_3`, beside the JVM `prima-model_3`, as Scala.js libraries are.
    moduleName := "prima-model",
    Compile / unmanagedSourceDirectories := Seq((primaModel / Compile / scalaSource).value),
    // No test sources, and deliberately not an empty set of them: this module's only suite
    // compares Prima against ojAlgo, which is a Java solver and cannot cross-compile.
    // Pointing `Test / unmanagedSourceDirectories` at it and excluding the file would leave
    // a project that runs zero tests and reports success, which is the failure mode the
    // build already warns about for `test` under sbt 2.
  )

// `MpsReader.fromFile` is the only `java.nio.file` here and `fromString` is beside it, so
// the linker drops the one a browser cannot use and keeps the one it can.
lazy val primaMpsJs = project
  .in(file("modules/prima-mps-js"))
  .enablePlugins(ScalaJSPlugin)
  .dependsOn(primaCoreJs)
  .settings(scalaJsSettings)
  .settings(
    name := "prima-mps-js",
    // Published as `prima-mps_sjs1_3`, beside the JVM `prima-mps_3`, as Scala.js libraries are.
    moduleName := "prima-mps",
    Compile / unmanagedSourceDirectories := Seq((primaMps / Compile / scalaSource).value),
    Test / unmanagedSourceDirectories := Seq((primaMps / Test / scalaSource).value),
  )

// The browser playground: an MPS editor that solves in the page, built on the two modules
// above. An application, not a library -- `scalaJSUseMainModuleInitializer` gives the linker
// an entry point -- so it is never published. `site/playground.html` loads its output, and
// `.github/workflows/pages.yml` puts the two together.
//
// Its logic (`Run`, `Geometry`, `Examples`) is plain Scala with a suite run on Node; only
// `App` touches the DOM, through Laminar.
lazy val primaPlayground = project
  .in(file("modules/prima-playground"))
  .enablePlugins(ScalaJSPlugin)
  .dependsOn(primaCoreJs, primaMpsJs)
  .settings(scalaJsSettings)
  .settings(
    name := "prima-playground",
    publish / skip := true,
    scalaJSUseMainModuleInitializer := true,
    libraryDependencies ++= Seq(
      "com.raquo"    % "laminar_sjs1_3"     % laminarVersion,
      "org.scala-js" % "scalajs-dom_sjs1_3" % scalajsDomVersion,
    ),
  )


// Not cross-compiled, and none of them for a language reason:
//
//   prima-ojalgo    wraps a Java solver
//   prima-ortools   wraps a native one
//   prima-cyfra     is a Vulkan backend
//   prima-netlib    and prima-validation exist to run file-based benchmark suites
//
// `prima-zio` could be ported -- ZIO cross-publishes -- and is left out because nothing
// on the JavaScript side is effectful yet.

// One entry point for the JavaScript half. `testFull`, not `test`: under sbt 2 `test` is
// incremental and reports success having run nothing. `primaModelJs` is compile-checked
// only: it has no JS-runnable suite, and a library has nothing for the linker to start from.
addCommandAlias(
  "crossJs",
  "primaCoreJs/testFull; primaMpsJs/testFull; primaModelJs/compile; primaPlayground/testFull",
)

// Effect boundary. Solver runs, cancellation and device interaction are ZIO
// effects; the core stays effect-free so it can be called from anywhere.
lazy val primaZio = project
  .in(file("modules/prima-zio"))
  .dependsOn(primaCore % "compile->compile;test->test")
  .settings(commonSettings)
  .settings(
    name := "prima-zio",
    libraryDependencies ++= Seq(
      "dev.zio" %% "zio"         % zioVersion,
      "dev.zio" %% "zio-streams" % zioVersion,
    ),
  )

// ojAlgo backend: pure-JVM simplex/interior-point. Doubles as the correctness
// oracle Prima's own results are checked against.
lazy val primaOjalgo = project
  .in(file("modules/prima-ojalgo"))
  .dependsOn(primaCore % "compile->compile;test->test")
  .settings(commonSettings)
  .settings(
    name := "prima-ojalgo",
    libraryDependencies += "org.ojalgo" % "ojalgo" % ojalgoVersion,
  )

// MPS reader. Pure parsing, no third-party dependencies, so it is aggregated
// and runs in CI like the rest. It exists to reach the standard LP test
// corpora — Netlib above all — which no amount of hand-written fixtures
// substitutes for.
lazy val primaMps = project
  .in(file("modules/prima-mps"))
  .dependsOn(primaCore % "compile->compile;test->test")
  .settings(commonSettings)
  .settings(
    name := "prima-mps",
  )

// GPU backend spike. Cyfra compiles a Scala 3 DSL to SPIR-V and runs it on
// Vulkan, which on macOS means MoltenVK translating to Metal.
//
// Not aggregated into the root project: it needs a working Vulkan loader and an
// ICD at runtime, which no CI runner is guaranteed to have, and Cyfra is
// LGPL-2.1 where the rest of this build is Apache-2.0. Keeping it a separate,
// opt-in module contains both.
val cyfraVersion = "0.1.0-RC1"
val lwjglVersion = "3.4.3"

// The module is configured for macOS on Apple Silicon, which is where the spike
// was run. Everything host-specific is gated on these so that another platform
// gets a build that compiles and simply has no Vulkan wiring, rather than one
// that fails at runtime in a way that looks like a driver problem.
val isMacArm =
  sys.props.get("os.name").exists(_.toLowerCase.startsWith("mac")) &&
    sys.props.get("os.arch").contains("aarch64")
val homebrewLib = "/opt/homebrew/lib"
val moltenVkIcd = file("/opt/homebrew/etc/vulkan/icd.d/MoltenVK_icd.json")

lazy val primaCyfra = project
  .in(file("modules/prima-cyfra"))
  .dependsOn(primaCore % "compile->compile;test->test")
  .settings(commonSettings)
  .settings(
    name := "prima-cyfra",
    publish / skip := true,
    libraryDependencies ++= Seq(
      "io.computenode" %% "cyfra-core"    % cyfraVersion,
      "io.computenode" %% "cyfra-dsl"     % cyfraVersion,
      "io.computenode" %% "cyfra-runtime" % cyfraVersion,
    ),
    // LWJGL resolves its native bindings by classifier and Cyfra declares only
    // the Java side, so the host's classifier has to be added here. Gated on
    // the actual host: hardcoding `natives-macos-arm64` would leave a Linux
    // build with no usable natives, failing at runtime with an
    // UnsatisfiedLinkError that reads as a missing driver rather than a build
    // misconfiguration. Cyfra pulls the Linux natives transitively already.
    libraryDependencies ++= (
      if isMacArm then
        Seq("lwjgl", "lwjgl-vma")
          .map(lib => ("org.lwjgl" % lib % lwjglVersion).classifier("natives-macos-arm64"))
      else Seq.empty
    ),
    // The whole org.lwjgl set has to move together. Cyfra declares lwjgl,
    // lwjgl-vma *and* lwjgl-vulkan at its own 3.4.0; only the first two are
    // named above, so raising lwjglVersion on its own reconciled those and left
    // lwjgl-vulkan behind -- a split LWJGL set, which its own docs rule out and
    // which surfaces as a NoSuchMethodError from the bindings into a
    // differently-versioned core. `primaCyfra/Test/compile` cannot see it, since
    // pure-Java bindings compile against any core; only running on a host with a
    // Vulkan stack can. Listing lwjgl-vulkan here is what keeps it tracking
    // lwjglVersion -- a further org.lwjgl module appearing in Cyfra's POM would
    // need adding to this list too.
    dependencyOverrides ++= Seq("lwjgl", "lwjgl-vma", "lwjgl-vulkan")
      .map(lib => "org.lwjgl" % lib % lwjglVersion),
    Test / fork := true,
    // Only point the loader at a specific ICD when that ICD actually exists.
    // Setting VK_ICD_FILENAMES to a missing path makes the Vulkan loader skip
    // normal driver discovery rather than fall back to it, so an unconditional
    // value would break machines that are otherwise perfectly capable.
    Test / envVars ++= (
      if moltenVkIcd.exists then Map("VK_ICD_FILENAMES" -> moltenVkIcd.getAbsolutePath) else Map.empty
    ),
    // The fallback path, not DYLD_LIBRARY_PATH. The latter is searched by leaf name
    // ahead of every install path, so Homebrew's `libzip` (an unrelated library that
    // happens to share the name) replaced the JDK's own `lib/libzip.dylib` and the
    // forked test JVM died before running anything: `UnsatisfiedLinkError:
    // java.util.zip.Inflater.initIDs()`. The fallback is consulted only for a
    // library not found otherwise, which is the Vulkan loader's case and not the
    // JDK's. Setting it replaces dyld's default, so that default is kept behind it,
    // and an inherited value survives.
    Test / envVars ++= (
      if isMacArm && file(homebrewLib).isDirectory then
        val inherited = sys.env.get("DYLD_FALLBACK_LIBRARY_PATH").filter(_.nonEmpty)
          .getOrElse(s"${sys.props("user.home")}/lib:/usr/local/lib:/usr/lib")
        Map("DYLD_FALLBACK_LIBRARY_PATH" -> s"$homebrewLib:$inherited")
      else Map.empty
    ),
    // Deliberately no -Dorg.lwjgl.librarypath: LWJGL ships its own natives and
    // pointing it at Homebrew's makes it report a version mismatch. Only the
    // Vulkan loader and ICD come from outside, via the env vars above.
  )

// Netlib LP corpus. Not aggregated: the suite downloads its instances on first
// run and skips itself when they are absent and cannot be fetched, so it needs
// network access once and no CI runner is obliged to have it.
//
// The download lives in the suite rather than in an sbt task deliberately.
// sbt 2 caches task results in a machine-wide action cache that `clean` does
// not clear, so a fetch task that failed once would keep replaying its failure;
// and a corpus that provisions itself keeps the module self-contained.
lazy val primaNetlib = project
  .in(file("modules/prima-netlib"))
  .dependsOn(primaCore % "compile->compile;test->test", primaMps)
  .settings(commonSettings)
  .settings(
    name := "prima-netlib",
    publish / skip := true,
    Test / fork := true,
    Test / envVars += "PRIMA_NETLIB_DIR" ->
      ((ThisBuild / baseDirectory).value / "target" / "netlib").getAbsolutePath,
  )


// Cross-backend validation: Prima vs ojAlgo on a ladder of LP instances.
lazy val primaValidation = project
  .in(file("modules/prima-validation"))
  // `primaMps` for the TIMES demo12 instance, which ships as MPS under test resources.
  .dependsOn(primaCore % "compile->compile;test->test", primaOjalgo, primaMps % "test->compile")
  .settings(commonSettings)
  .settings(
    name := "prima-validation",
    publish / skip := true,
  )

// The modeling layer: names, expressions and duals in the caller's own row
// numbering, over whichever backend `LpSolver` reaches. Depends on the core and
// on nothing else -- a model that could only be solved by the solver it was
// written against would not be a modeling layer.
lazy val primaModel = project
  .in(file("modules/prima-model"))
  .dependsOn(primaCore % "compile->compile;test->test", primaOjalgo % Test)
  .settings(commonSettings)
  .settings(
    name := "prima-model",
    Test / fork := true,
  )

val ortoolsVersion = "9.15.6755"

// `ortools-java` declares every platform's natives as runtime dependencies --
// five of them, about a hundred megabytes -- because a Maven POM has no way to
// say "whichever one this machine is". Naming the host's and excluding the rest
// is the same thing the LWJGL classifier does above, in the other direction.
val ortoolsPlatform: Option[String] =
  val os   = sys.props.getOrElse("os.name", "").toLowerCase
  val arch = sys.props.getOrElse("os.arch", "")
  if os.startsWith("mac") then Some(if arch == "aarch64" then "darwin-aarch64" else "darwin-x86-64")
  else if os.startsWith("linux") then Some(if arch == "aarch64" then "linux-aarch64" else "linux-x86-64")
  else if os.startsWith("windows") then Some("win32-x86-64")
  else None

lazy val primaOrtools = project
  .in(file("modules/prima-ortools"))
  .dependsOn(primaCore % "compile->compile;test->test", primaModel % "compile->compile;test->test")
  .settings(commonSettings)
  .settings(
    name := "prima-ortools",
    publish / skip := true,
    libraryDependencies += ("com.google.ortools" % "ortools-java" % ortoolsVersion)
      .exclude("com.google.ortools", "ortools-linux-x86-64")
      .exclude("com.google.ortools", "ortools-darwin-x86-64")
      .exclude("com.google.ortools", "ortools-win32-x86-64")
      .exclude("com.google.ortools", "ortools-linux-aarch64")
      .exclude("com.google.ortools", "ortools-darwin-aarch64"),
    // Nothing at all on an unrecognised host, so the module still compiles and
    // fails at load time with OR-Tools' own message rather than at resolution
    // with a coordinate nobody published.
    libraryDependencies ++=
      ortoolsPlatform.map(p => "com.google.ortools" % s"ortools-$p" % ortoolsVersion).toSeq,
    Test / fork := true,
  )


// Runnable examples, each with a suite that asserts its answer so it cannot rot. Run one with
// `sbt "primaExamples/runMain io.github.oluies.prima.examples.ModelExample"`.
lazy val primaExamples = project
  .in(file("modules/prima-examples"))
  .dependsOn(primaCore, primaModel, primaMps)
  .settings(commonSettings)
  .settings(
    name := "prima-examples",
    publish / skip := true,
  )

lazy val root = project
  .in(file("."))
  .aggregate(
    primaCore,
    primaZio,
    primaOjalgo,
    primaMps,
    primaValidation,
    primaModel,
    primaExamples,
  )
  .settings(
    name := "prima",
    publish / skip := true,
  )
