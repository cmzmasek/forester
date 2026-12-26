forester
========

**forester** is an open-source Java library and command-line toolkit for
phylogenetics and evolutionary genomics: reading and writing phylogenetic trees,
gene-tree / species-tree reconciliation, ortholog inference, protein-domain and
sequence analysis, and the data structures behind them. It is the reference
implementation of the **phyloXML** format.

Its best-known component is **Archaeopteryx**, an interactive viewer and editor
for phylogenetic trees.

> ### 🌳 Looking for Archaeopteryx?
>
> Archaeopteryx — the interactive tree viewer and editor — has its own home:
>
> - **Home page & downloads → <https://cmzmasek.github.io/archaeopteryx/>**
> - **Documentation & releases → <https://github.com/cmzmasek/archaeopteryx>**
> - **Online version (Archaeopteryx.js, runs in the browser) → <https://cmzmasek.github.io/archaeopteryx-js/>**
>
> Native installers (macOS `.dmg`, Windows `.msi`, Linux `.deb`) bundle a Java
> runtime, so there is nothing else to install. The Archaeopteryx **source code**
> lives in *this* repository, under
> [`forester/java/src/org/forester/archaeopteryx/`](forester/java/src/org/forester/archaeopteryx).

> ### 🧬 Need a tree to look at?
>
> **phylobuild** builds a well-annotated protein phylogeny from a FASTA file in a
> single command — Pfam domain architectures, taxonomy and branch support — and
> writes **phyloXML**, so the result opens in Archaeopteryx with its domains,
> names and support already in place.
>
> - **<https://github.com/cmzmasek/phylobuild>**
>
> A separate project, not part of this repository; it uses forester to write its
> output.


What's in forester
------------------

- **Archaeopteryx** (`org.forester.archaeopteryx`) — the interactive tree viewer
  and editor (see the links above).
- **phyloXML & tree I/O** (`org.forester.io`, `org.forester.phylogeny`) — the
  reference implementation of the
  [phyloXML](https://doi.org/10.1186/1471-2105-10-356) format (reader, writer,
  object model), plus Newick / New Hampshire (NH/NHX), Nexus and Auspice /
  Nextstrain JSON parsers, and the phylogeny data structures they build. The
  Newick and Nexus parsers read `[&key=value,...]` annotations as written by
  BEAST, MrBayes, FigTree, TreeTime and Nextstrain (support values, node ages and
  dates, traits, colors) **by default**; call
  `setParseBeastStyleExtendedTags(false)` on the parser to keep each annotation
  as a plain `nh:comment` property instead. The phyloXML schema is in this
  repository under `forester/resources/phyloxml_schema/`; the `phyloxml.org`
  domain is not under the format authors' control and must not be used as a
  source for it. A `Phylogeny` writes itself back out with `toNewHampshire()`,
  `toNewHampshireX()`, `toNexus()` and `toPhyloXML(level)`; `toAscii()` draws it
  as plain ASCII for a terminal:

  ```
  +-- Archosauria
     +-- Crocodylia
     `-- Dinosauria
        +-- Ornithischia
        |  +-- Stegosaurus
        |  `-- Triceratops
        `-- Saurischia
  ```

  Structure and names only; a node is named as `toNewHampshire()` would name it.
  It refuses a tree of more than `Phylogeny.MAX_ASCII_EXTERNAL_NODES` (1000)
  tips, or one that many nodes deep.
- **SDI / GSDI / GSDIR** (`org.forester.sdi`) — speciation–duplication inference:
  reconcile a gene tree against a species tree to infer gene duplications and
  speciations.
- **RIO** (`org.forester.rio`) — Resampled Inference of Orthologs.
- **surfacing** (`org.forester.surfacing`) — genome-wide protein-domain-architecture
  analysis and comparison.
- **MSA tools** (`org.forester.msa`, `org.forester.msa_compactor`) —
  multiple-sequence-alignment reading/writing, entropy, consensus, and compaction.
- **evoinference** (`org.forester.evoinference`) — distance-matrix methods
  (e.g. neighbor-joining).
- Supporting packages: sequence, species, protein, Gene Ontology (`go`),
  sequence/taxonomy web-service clients (`ws`), and general utilities.

**Command-line tools** live in `org.forester.application` — among them `gsdi`,
`rio`, `decorator`, `count_support`, `confadd`, `nj`,
`phyloxml_converter`, the `msa_*` alignment utilities, and `aptx_render`. Each is
a `main`-class you can run from the built jar, e.g.:

```
java -cp forester.jar org.forester.application.gsdi
```

(run with no arguments for usage). Building the jar is described under
[For Developers](#for-developers).

**`aptx_render`** draws a tree with the same renderer and exporters as
Archaeopteryx, so a script produces the figure the window would show.

```
java -cp forester.jar org.forester.application.aptx_render \
     -size=170x120mm -dpi=300 -support  tree.xml  figure.pdf
```

The output format comes from the file extension (`.pdf`, `.svg`, `.eps`, `.png`,
`.jpg`, `.tiff`). The render starts from documented defaults, the figure saved with a
phyloXML tree (`-nofigure` ignores it) and the options you pass — never from settings
saved by the Archaeopteryx GUI — so the same command yields the same figure on any
machine. It needs a *display*, though no window is shown; on a headless server
run it under `xvfb-run`. The full option list is in
the [Archaeopteryx user manual](https://github.com/cmzmasek/archaeopteryx#rendering-figures-from-the-command-line),
or run it with `-help`.

**Embedding Archaeopteryx.** Another Swing program can host the viewer in one of
its own windows. `MainFrameApplication.createEmbeddedInstance(phylogenies,
configuration, title)` returns the viewer as a `JPanel`: add it to your window,
install its `getJMenuBar()` there, and call `end()` when you close it. `end()`
also closes the non-modal windows the viewer opened, without asking about
unsaved edits. An embedded viewer has no Exit item and never ends the JVM. It
leaves the look and feel alone and neither reads nor writes the standalone
app's saved settings, directories or recent files.


Citing
------

If you use **phyloXML** or the forester libraries, please cite:

- Han, M.V. & Zmasek, C.M. (2009): "phyloXML: XML for evolutionary biology and
  comparative genomics", *BMC Bioinformatics* 10:356.

For **Archaeopteryx**, see the citation information at
<https://github.com/cmzmasek/archaeopteryx> (a dedicated publication is in
preparation).


License
-------

GPL-3.0 — free and open source. See [`LICENSE`](LICENSE). © Christian M. Zmasek.


For Developers
--------------

### Clone

```
git clone https://github.com/cmzmasek/forester.git
cd forester
```

### Prerequisites

- **JDK 21 or newer** — the build targets `release 21`; an older JDK fails with
  *"release version 21 not supported"*.
- **Apache Ant**.

All Java library dependencies (FlatLaf, OpenPDF, Apache Commons Codec, OpenChart,
and VectorGraphics2D) and the bundled fonts are vendored in
`forester/java/resources/` and unpacked into the output jar by the build, so there
is no separate dependency-management step.

### Build

From the `forester/java` directory:

```
cd forester/java
ant all
```

This compiles the sources and produces the self-contained
`forester/java/forester.jar`, whose manifest main class is
`org.forester.archaeopteryx.Archaeopteryx` (so `java -jar forester.jar` launches
Archaeopteryx; the command-line tools are run via `-cp`, as shown above).

> If your default `java` is older than 21, point Ant at a newer JDK, e.g.
> `JAVA_HOME=/path/to/jdk-21 ant all`.

### Run the test suite

The test suite (`org.forester.test.Test`) resolves its test data relative to the
repository root, so run it from there, with the compiled classes and the bundled
libraries on the classpath:

```
java -Duser.dir="$(pwd)" -cp "forester/java/classes:forester/java/resources/*" org.forester.test.Test
```

Its last lines count the successful and the failed tests. Many tests drive the
Archaeopteryx window, so run it with a display: without one those tests pass
without doing anything. GitHub runs it on every push to master, on Linux under a
virtual display (`xvfb-run`) with and without a window manager, and on Windows
(`.github/workflows/test-suite.yml`). On a high-resolution (Retina) screen add
`-Dsun.java2d.uiScale=1`. Any test class also runs on its own (the tests are
kept out of the jar), for example:

```
java -Duser.dir="$(pwd)" -cp "forester/java/classes:forester/java/resources/*" org.forester.archaeopteryx.CladeBoxesTest
```

New or changed code should come with tests — see the existing `*Test` classes for
the established patterns.

### Installers and continuous integration

The Archaeopteryx installers are built with the JDK's **`jpackage`**, which
bundles a Java runtime with the app. `jpackage` builds only for the system it
runs on. On macOS, from `forester/java`:

```
ant jpackage-dmg          # -> dist/Archaeopteryx-<version>.dmg
ant jpackage-app-image    # -> dist/Archaeopteryx.app only
```

The version comes from `AptxConstants.java`. macOS and Windows reject a bundle
version with a leading zero, so the bundle's is written without the leading `0.`
(`0.11.220` → `11.220`); the app's `Info.plist` and the file names carry the real
one. The icons are in `archaeopteryx_icon_assets/`.

`.github/workflows/installers.yml` builds all four installers when a **version
tag** (`*.*.*`) is pushed, or on a manual run from the **Actions** tab:

| Runner | Output |
|--------|--------|
| `macos-latest` (Apple Silicon) | `Archaeopteryx-<version>-apple-silicon.dmg` |
| `macos-15-intel` (Intel) | `Archaeopteryx-<version>-intel.dmg` |
| `windows-latest` | `.msi` (needs WiX 3, which a step puts on `PATH`) |
| `ubuntu-latest` | `.deb` (needs `fakeroot`) |

Each mac job checks that its launcher is of the architecture the file name
states. On a tag push the `release` job attaches the four installers to a GitHub
Release for the tag, a **prerelease** while the version is `0.x`. Nothing is
code-signed or notarized, hence the first-launch prompts described on the
Archaeopteryx site.

To cut a release: set `VERSION` in `AptxConstants.java`, commit, then tag and push
the tag (`git tag 0.11.220 && git push origin 0.11.220`).

### The Archaeopteryx home page and public downloads

The home page <https://cmzmasek.github.io/archaeopteryx/> and the user manual
are in a separate repository,
[`cmzmasek/archaeopteryx`](https://github.com/cmzmasek/archaeopteryx): the page is
`docs/index.html`, served by GitHub Pages from `main` as it is (a push is live
within about a minute); the manual is its `README.md`. GitHub Pages paths are
case-sensitive: the URL is the lowercase `…/archaeopteryx/`.

The page's **Download** button points at that repository's own
[latest release](https://github.com/cmzmasek/archaeopteryx/releases/latest). Its
`release.yml` workflow, run by hand from the **Actions** tab, checks out
`forester` at a given ref, builds the four installers as `installers.yml` does
and publishes them there (pass `prerelease=false` so that "latest" moves). A
`forester` tag alone does not change what the home page offers.
