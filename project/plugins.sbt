// Scala.js, for the cross-compiled core, MPS reader and modelling layer. Published for
// sbt 2 as `sbt-scalajs_sbt2_3`.
addSbtPlugin("org.scala-js" % "sbt-scalajs" % "1.23.0")

// Releases to Maven Central's Central Portal from a `v*` tag: version from the tag (sbt-dynver),
// signing (sbt-pgp) and upload, driven by .github/workflows/release.yml.
addSbtPlugin("com.github.sbt" % "sbt-ci-release" % "1.12.1")
