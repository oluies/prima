# Releasing

One tag publishes everything. Pushing `vX.Y.Z` runs four workflows:

| Workflow | Publishes | To | Credentials |
| --- | --- | --- | --- |
| `release.yml` | `prima-core`, `prima-model`, `prima-mps` (JVM and Scala.js), `prima-zio`, `prima-ojalgo` | Maven Central, group `io.github.oluies` | four repository secrets |
| `release-python.yml` | `prima-lp`: wheels for Linux (x86_64, aarch64), macOS (arm64, x86_64) and Windows (x64), plus the sdist | PyPI | trusted publishing, no secret |
| `release-npm.yml` | `prima-lp`, the WebAssembly build | npm, with provenance | trusted publishing, no secret |
| `release-crates.yml` | `prima-lp`, the Rust crate | crates.io | trusted publishing, no secret |

They run independently. If one fails, the others are unaffected; fix the cause and re-run
that workflow from the Actions tab, on the same tag.

## Once, before the first release

### Maven Central

1. **Namespace.** Sign in at <https://central.sonatype.com> with the GitHub account `oluies`.
   The namespace `io.github.oluies` is then verified automatically. Check it under
   *Namespaces*.
2. **User token.** Go to *Account -> Generate User Token*. It gives a name and a password.
3. **Signing key.** Every artifact is signed:

   ```bash
   gpg --quick-gen-key "Prima releases <you@example.com>" ed25519 sign never
   gpg --list-secret-keys --keyid-format long      # note the key id
   gpg --keyserver keys.openpgp.org --send-keys <key-id>
   ```

   Central checks signatures against the public keyservers. `keys.openpgp.org` only
   publishes the key's email address after you confirm it through the email it sends.
4. **Repository secrets** (*Settings -> Secrets and variables -> Actions*):

   | Secret | Value |
   | --- | --- |
   | `PGP_SECRET` | `gpg --armor --export-secret-keys <key-id> \| base64` |
   | `PGP_PASSPHRASE` | the key's passphrase |
   | `SONATYPE_USERNAME` | the token's name |
   | `SONATYPE_PASSWORD` | the token's password |

   Or with the CLI: `gh secret set PGP_SECRET --repo oluies/prima` and paste the value when
   asked. That keeps it out of your shell history.

### PyPI

1. Create an account at <https://pypi.org> and turn on two-factor authentication.
2. Go to *Your account -> Publishing -> Add a new pending publisher -> GitHub*:
   - PyPI project name `prima-lp`
   - owner `oluies`
   - repository `prima`
   - workflow `release-python.yml`
   - environment `pypi`

   "Pending" means the project is created by its first upload, and it reserves the name for
   this workflow until then.
3. In this repository: *Settings -> Environments -> New environment* named `pypi`. Add
   yourself as a required reviewer, and every PyPI release then waits for your approval.

### npm

npm allows a trusted publisher only on a package that already exists, so the first version
goes up by hand. **0.1.0 was published this way on 2026-12-18.** For a new package npm first
shows a placeholder, `0.0.0-stage`, while it reviews the upload; the real version appears once
the review clears. `release-npm.yml` skips any version that is already on npm, so the `v0.1.0`
tag's npm job passes without publishing twice.

1. Create an account at <https://www.npmjs.com> with two-factor authentication. Then run
   `npm login`.
2. Publish 0.1.0 from your machine. This needs Rust with the wasm32 target and `wasm-pack`,
   as `rust/prima-wasm/js/README.md` describes:

   ```bash
   cd rust/prima-wasm/js
   npm run build && npm test
   npm publish --access public
   ```

3. On npmjs.com, open the package: *Settings -> Trusted publishing -> GitHub Actions*:
   - owner `oluies`
   - repository `prima`
   - workflow `release-npm.yml`
   - environment `npm`

   While you're there, choose *Require two-factor authentication and disallow tokens*, so
   only the workflow and you can publish.
4. In this repository, create an environment named `npm`, as for PyPI.

Until step 3 is done, `release-npm.yml` fails at the publish step. That is harmless: the
other two registries are unaffected.

### crates.io

crates.io, like npm, lets a crate configure a trusted publisher only once it exists, so the
first version goes up by hand:

1. Sign in at <https://crates.io> with GitHub and verify an email address under *Account
   Settings*. Create an API token there with the `publish-new` scope, and run `cargo login`,
   pasting the token when asked.
2. Publish 0.1.0 from your machine:

   ```bash
   cd rust
   cargo test -p prima-lp
   cargo publish -p prima-lp
   ```

3. On crates.io, open the crate: *Settings -> Trusted Publishing -> Add*: GitHub, owner
   `oluies`, repository `prima`, workflow `release-crates.yml`, environment `crates`. Then
   delete the API token from step 1; nothing needs it after this.
4. In this repository, create an environment named `crates`, as for PyPI.

`release-crates.yml` skips a version crates.io already has, so a tag naming the version
published by hand passes rather than failing.

## Each release

1. **Pick the version** (semantic versioning; `0.x` while the API settles) and set it in the two
   files the tag is checked against:
   - `rust/prima-py/Cargo.toml`: `version = "X.Y.Z"` (the Python wheels take theirs from here)
   - `rust/prima-wasm/js/package.json`: `"version": "X.Y.Z"`
   - `rust/prima-core/Cargo.toml`: `version = "X.Y.Z"` (the Rust crate)

   The Scala version needs no edit: sbt-dynver reads it from the tag.
2. **Merge that** through a pull request as usual, so `main` is green with the new version.
3. **Tag `main` and push the tag:**

   ```bash
   git switch main && git pull
   git tag -a vX.Y.Z -m "Prima X.Y.Z"
   git push origin vX.Y.Z
   ```

4. **Watch** the four workflows under *Actions*, and approve the `pypi`, `npm` and `crates`
   environments if you gave them reviewers. If a tag doesn't match its file, that workflow
   stops before building anything. Delete the tag (`git push origin :vX.Y.Z`), fix the file,
   and tag again.
5. **Check** that each package resolves:

   ```bash
   # Maven Central can take up to 30 minutes to show a release
   cs resolve io.github.oluies:prima-core_3:X.Y.Z
   uvx --from prima-lp==X.Y.Z python -c "import prima_lp; print(prima_lp.linprog(c=[1], bounds=(0, 1)).status)"
   npm view prima-lp@X.Y.Z dist.tarball
   cargo info prima-lp@X.Y.Z
   ```

6. **Draft a GitHub release** from the tag (`gh release create vX.Y.Z --generate-notes`) if you
   want release notes.

A version cannot be replaced on any of the three registries once it is published. A broken
release is fixed by publishing the next patch version, not by re-tagging.

## Not published

- **`prima-ortools`.** Its native libraries are per platform.
- **`prima-validation`, `prima-netlib`, `prima-cyfra` and `prima-examples`.** These are tests
  and examples, not libraries.
