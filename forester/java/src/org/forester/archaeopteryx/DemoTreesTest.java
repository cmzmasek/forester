// forester -- software libraries and applications
// for evolutionary biology and genomics.
// Copyright (C) 2026 Christian M. Zmasek
// All rights reserved
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program. If not, see <https://www.gnu.org/licenses/>.
//
// Contact: czmasek at jcvi dot org

package org.forester.archaeopteryx;

import java.awt.Color;
import java.io.File;
import java.util.HashMap;
import java.util.Iterator;
import java.util.Map;

import org.forester.archaeopteryx.tools.NodeDataImporter;
import org.forester.archaeopteryx.tools.TipDateExtractor;
import org.forester.io.parsers.nexus.NexusPhylogeniesParser;
import org.forester.io.parsers.phyloxml.PhyloXmlParser;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.NodeVisualData;
import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.factories.ParserBasedPhylogenyFactory;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;
import org.forester.util.ForesterConstants;
import org.forester.util.ForesterUtil;

/**
 * Anti-rot guard for the {@code forester/demo/} gallery: every committed demo tree (see
 * {@link org.forester.demo.DemoTreeGenerator}) must still parse cleanly -- the phyloXML demos additionally VALIDATE
 * against the phyloXML schema (see {@link #load}) -- AND still carry the data its feature needs to be demonstrable.
 * Headless -- parsing + model inspection, no GUI. If a parser or the property/taxonomy model changes in a way that
 * breaks a demo, this fails in the always-run suite instead of the demo silently rotting.
 *
 * <p>When a new demo tree is added (per the "one demo tree per new feature" convention), add a shape check here.
 */
public final class DemoTreesTest {

    private static final String DEMO_DIR = System.getProperty( "user.dir" ) + File.separator + "forester"
            + File.separator + "demo" + File.separator;

    /** Whether the phyloXML XSD is on the classpath (staged by Ant {@code copy_resources}). When present, {@link #load}
     *  VALIDATES each phyloXML demo against the schema; when absent (a raw IDE compile that skipped that step), it falls
     *  back to the lenient parser + a one-time note. A missing XSD is an ENVIRONMENT gap, NOT demo rot, so it must not
     *  hard-fail every demo -- mirrors {@link DemoTreesGalleryTest}, which SKIPS its bundle check rather than failing.
     *  Decided ONCE here, distinct from a genuine per-file parse/validation failure. */
    private static final boolean XSD_ON_CLASSPATH = xsdOnClasspath();

    private static boolean xsdOnClasspath() {
        final boolean present = PhyloXmlParser.class.getClassLoader()
                .getResource( ForesterConstants.LOCAL_PHYLOXML_XSD_RESOURCE ) != null;
        if ( !present ) {
            System.out.println( "  [DemoTreesTest] NOTE: the phyloXML XSD (" + ForesterConstants.LOCAL_PHYLOXML_XSD_RESOURCE
                    + ") is not on the classpath (Ant copy_resources not staged?) -- checking the demos WITHOUT schema "
                    + "validation" );
        }
        return present;
    }

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "DemoTrees: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        boolean ok = true;
        // size-by: a numeric property to scale by
        ok &= hasNumericRef( "size-by-property.xml", "data:read_count" );
        // color-by: a categorical property (palette) AND a numeric one (gradient)
        ok &= hasCategoricalRef( "color-by-property.xml", "data:host" );
        ok &= hasNumericRef( "color-by-property.xml", "data:year" );
        ok &= hasHostlessTip( "color-by-property.xml" ); // feeds the legend's dashed "no value" row
        ok &= colorBranchesOk( "color-branches.xml" );
        ok &= showOnlyMatchesOk( "show-only-matches.xml" );
        // ... with a date on every tip, for the From / To sliders, and a region to colour by
        ok &= hasNumericRef( "show-only-matches.xml", "data:num_date" );
        ok &= hasCategoricalRef( "show-only-matches.xml", "data:region" );
        ok &= colorByRankPriorityPairOk( "color-by-rank-priority.xml", "color-by-rank-priority-sparse.xml" );
        // annotation columns: categorical + numeric + text properties
        ok &= hasCategoricalRef( "annotation-columns.xml", "data:host" );
        ok &= hasNumericRef( "annotation-columns.xml", "data:viral_load" );
        ok &= hasCategoricalRef( "annotation-columns.xml", "data:clade" );
        // symbol columns: a binary flag + a categorical host, both rendered as shape (SYMBOL) marks
        ok &= hasAtLeastTips( "label-properties.xml", 8 );
        // the point of this demo is a tip carrying MANY fields, one of them different on every tip (so it is
        // offered for the label but not as a colour) -- a regression that thinned it out would gut the demo
        ok &= hasCategoricalRef( "label-properties.xml", "data:host" );
        ok &= hasCategoricalRef( "label-properties.xml", "data:passage" );
        ok &= hasNumericRef( "label-properties.xml", "data:year" );
        ok &= hasSixFieldsWithAUniqueOne( "label-properties.xml" );
        ok &= hasAtLeastTips( "symbol-columns.xml", 8 );
        ok &= hasCategoricalRef( "symbol-columns.xml", "data:resistant" );
        ok &= hasCategoricalRef( "symbol-columns.xml", "data:host" );
        // stacked bar columns: three numeric read-count fields that MERGE into one segmented (stacked) bar per tip
        ok &= hasAtLeastTips( "stacked-bar-columns.xml", 8 );
        ok &= hasNumericRef( "stacked-bar-columns.xml", "data:firmicutes" );
        ok &= hasNumericRef( "stacked-bar-columns.xml", "data:bacteroidetes" );
        ok &= hasNumericRef( "stacked-bar-columns.xml", "data:proteobacteria" );
        // colorize by rank / clade bands: each TIP carries its 'order' in-tree, so it colorizes OFFLINE (no prompt)
        // into 3 clades -- even though the Carnivora clade root is deliberately mis-annotated 'Rodentia' (a tip's
        // own identity wins over the wrong internal annotation)
        ok &= hasRank( "colorize-by-rank.xml", "order" );
        ok &= colorizesOfflineInto( "colorize-by-rank.xml", "order", 3 );
        ok &= reportsIgnoredAnnotation( "colorize-by-rank.xml", "order", "Rodentia" );
        // lineage as metadata fields: no internal taxonomy, yet the tree's own annotations place every tip offline
        // through its ncbi:<rank> fields -- 4 clades at family, 3 at order -- and nothing is ever looked up
        ok &= hasCategoricalRef( "ncbi-lineage-metadata.xml", "ncbi:family" );
        ok &= placesFromFields( "ncbi-lineage-metadata.xml", "family", 4 );
        ok &= placesFromFields( "ncbi-lineage-metadata.xml", "order", 3 );
        // the internal-taxa check demo: four annotated internal nodes, three wrong in three different ways, three
        // corrections proposed -- all found OFFLINE from the tips' ncbi: fields
        ok &= internalTaxaCheckFinds( "internal-taxa-check.xml" );
        // the joint rules: a vipr: field places, an unannotated tip is swept in without a vote, an annotated node's
        // word reaches its bare tip, a contradicted node is reported, strain is no rank, a scheme of the file's own is
        ok &= rankNoVoteOk( "rank-no-vote.xml" );
        // shaded clade boxes and their crowded twin: the counts and the saved figures their README rows quote
        ok &= cladeBoxesOk();
        // shaded boxes with a bracket column: the counts and the saved figure its README row quotes
        ok &= cladeBoxesWithBracketsOk();
        // scale axis: a phylogram with real branch lengths (so the labeled distance axis has ticks)
        ok &= hasBranchLengths( "scale-axis.xml" );
        // break long branches: a phylogram with branch lengths AND a genuine outlier branch (> the auto cap), so the
        // "Break Long Branches" option actually has something to break, plus internal bootstrap support (so the demo
        // shows the support values stay clear of the break mark)
        ok &= hasBranchLengths( "long-branch-break.xml" );
        ok &= hasOutlierBranch( "long-branch-break.xml" );
        ok &= hasInternalConfidence( "long-branch-break.xml" );
        // node age bars: internal nodes carry a phyloXML <date> with a min/max interval + branch lengths (dated tree)
        ok &= hasBranchLengths( "node-hpd-bars.xml" );
        ok &= hasInternalDateInterval( "node-hpd-bars.xml" );
        ok &= isDetectedTimeTree( "node-hpd-bars.xml", AptxUtil.TIME_TREE_KIND.DATED ); // dated -> auto-labelled
        // zebra stripes: enough tips for alternating row bands to be meaningful + a categorical + numeric column to track
        ok &= hasAtLeastTips( "zebra-stripes.xml", 8 );
        ok &= hasCategoricalRef( "zebra-stripes.xml", "data:host" );
        ok &= hasNumericRef( "zebra-stripes.xml", "data:reads" );
        // reverse tip order: a ladder with several ordered tips so the tip-order reversal is unmistakable
        ok &= hasAtLeastTips( "reverse-tip-order.xml", 6 );
        // root-on-top orientation: a phylogram with several tips + branch lengths + internal support, so the vertical
        // dendrogram shows 45-degree tip labels and upright support/branch-length numbers
        ok &= hasAtLeastTips( "root-on-top.xml", 8 );
        ok &= hasBranchLengths( "root-on-top.xml" );
        ok &= hasInternalConfidence( "root-on-top.xml" );
        // re-rooting rules: a tree its file marks not re-rootable, and a declared-unrooted tree whose internal nodes
        // carry data (the root-free unrooted view + the warning before re-rooting)
        ok &= rootingDemosOk();
        // search emphasis: enough tips + a searchable token shared by a subset (so a search highlights several) +
        // internal confidence values (so "Dim Non-Matches" fading the support numbers too is demonstrable)
        ok &= hasAtLeastTips( "domain-architectures.xml", 6 );
        ok &= hasBranchLengths( "domain-architectures.xml" );
        ok &= hasDomainArchitectures( "domain-architectures.xml", 6 );

        // sequence alignment: tips carry equal-length aligned molecular sequences (the alignment shown beside the tree)
        ok &= alignmentDemoOk( "alignment.xml" );

        // "Tree share": the demo is only a demo if EVERY width-hungry track is really on the one tree -- long
        // labels, a domain architecture, an aligned sequence and a colourable field. Miss one and the crowding
        // the width budget exists to resolve never happens.
        ok &= alignmentDemoOk( "crowded-tracks.xml" );
        ok &= hasDomainArchitectures( "crowded-tracks.xml", 8 );
        ok &= hasCategoricalRef( "crowded-tracks.xml", "demo:family" );
        ok &= hasBranchLengths( "crowded-tracks.xml" );
        ok &= hasLongTipLabels( "crowded-tracks.xml", 30 );

        // The sequence-logo demo has to SHOW the cases its description promises, or it teaches nothing: a
        // fully conserved column, a graded one, a conserved-but-half-gapped one, and an all-gap one.
        ok &= alignmentDemoOk( "sequence-logo.xml" );
        ok &= sequenceLogoDemoOk( "sequence-logo.xml" );

        // "Auto-hide crowded data": the nest must actually BE a nest -- near-zero internal branches carrying
        // support -- and must still contain the contrasting roomy branches, including the lone zero-length one
        // whose number is kept ("zero is a value, not an absence").
        ok &= zeroLengthNestOk( "zero-length-nest.xml" );

        // "A branch number never lies across a branch that is not its own": the pair must be the SAME radiation at
        // two sizes -- the one that fits and the one that cannot -- so what the rule refuses is the crowding alone.
        // Whether they actually fit / crowd is measured where the paint is, in RadialBranchNumberRenderTest.
        ok &= radialNumbersPairOk( "radial-numbers-fit.xml", "radial-numbers-crowded.xml" );
        ok &= numbersAndNamesPairOk( "numbers-give-way.xml", "numbers-keep-their-place.xml" );

        // "a tip label never lies across another": the SAME radiation, named, at two sizes -- the one that fits and
        // the one that cannot -- so what the rule refuses is the crowding alone. Whether they actually fit / crowd
        // is measured where the paint is, in RadialTipLabelRenderTest.
        ok &= radialLabelsPairOk( "radial-labels-fit.xml", "radial-labels-crowded.xml" );

        // every generated demo is what the generator writes TODAY: a file can fall behind its generator
        ok &= demosAreFreshOk();

        // bat phylogeny: a large taxonomy tree (common + scientific names + synonyms at the tips, ranks on the clades)
        ok &= batTreeOk( "bat-phylogeny.xml" );

        // animal tree of life: the NESTED clade-levels demo -- three ranks annotated at once (phylum/class/order)
        ok &= animalTreeOk( "animal-tree-of-life.xml" );

        // lagomorph time tree: a dated species tree with clade + rank annotations, for the geologic axis + rank colorize
        ok &= lagomorphTreeOk( "lagomorph-time-tree.xml" );
        ok &= hasBranchLengths( "lagomorph-time-tree.xml" );
        ok &= isDetectedTimeTree( "lagomorph-time-tree.xml", AptxUtil.TIME_TREE_KIND.DATED );

        // filoviridae: a REAL filovirus phylogeny (Ebola/Marburg reps) with repseq:* metadata -> color by species
        ok &= hasAtLeastTips( "filoviridae-tree.xml", 13 );
        ok &= hasBranchLengths( "filoviridae-tree.xml" );
        ok &= hasCategoricalRef( "filoviridae-tree.xml", "repseq:species" ); // the demo colors by this
        ok &= hasCategoricalRef( "filoviridae-tree.xml", "repseq:host" );    // real host metadata present

        ok &= hasAtLeastTips( "heatmap-matrix.xml", 6 );
        ok &= hasNumericRef( "heatmap-matrix.xml", "data:s1" );
        ok &= hasNumericRef( "heatmap-matrix.xml", "data:s6" );

        // import annotations: a plain-named tip tree + a companion CSV whose "name" column must join onto EVERY tip
        ok &= hasAtLeastTips( "import-annotations.xml", 12 );
        ok &= csvJoinMatchesAllTips( "import-annotations.xml", "import-annotations.csv" );

        // pangenome presence/absence: a PLAIN 100-strain tree + a 40-gene ordinal (0..4) table with blank cells;
        // imported and shown with View > Clustergram, the matrix must lay out in the TABLE's column order
        ok &= pangenomeDemoOk( "pangenome-presence-absence.xml", "pangenome-presence-absence.tsv" );

        // sparse accessory genome: the matrix on which the two CLUSTERED column orders must disagree
        ok &= sparseAccessoryDemoOk( "sparse-accessory-genome.xml", "sparse-accessory-genome.tsv" );

        // import GTDB taxonomy: accession-named genome tree + a GTDB-Tk table whose classifications must apply to
        // EVERY tip, giving gtdb:<rank> properties + a species taxonomy
        ok &= hasAtLeastTips( "gtdb-genomes.xml", 14 );
        ok &= gtdbDemoOk( "gtdb-genomes.xml", "gtdb-classifications.tsv" );

        ok &= hasAtLeastTips( "search-emphasis.xml", 12 );
        ok &= tipsContaining( "search-emphasis.xml", "kinase", 4 );
        ok &= hasInternalConfidence( "search-emphasis.xml" );

        // node style: several tips carry a per-node NodeVisualData (font + node mark), for "Use Visual Styles" and
        // the Node Style editor (node menu / Tools)
        ok &= hasAtLeastTips( "node-visual-styles.xml", 5 );
        ok &= hasNodeVisualStyle( "node-visual-styles.xml", 3 );
        ok &= hasNodeShape( "node-visual-styles.xml", NodeVisualData.NodeShape.DIAMOND ); // round-trips the diamond

        // node data editor: one of everything the editor handles -- a tip with TWO sequences, properties, a
        // distribution, and a dated internal node with an event -- and every node reads into the editor's draft
        // model without a validation problem
        ok &= hasAtLeastTips( "node-data-editor.xml", 5 );
        ok &= nodeDataEditorDemoOk( "node-data-editor.xml" );
        ok &= nodeDataLinksDemosOk();
        ok &= genomeRegionsDemosOk();
        ok &= savedFigureDemosOk();
        ok &= nodeClickTargetsDemoOk();

        // tree properties (View > Tree Properties): tree-level identifier / type / unit, two kinds of support
        // values, a polytomy and a zero-length branch, and mixed annotation coverage -- every section has content
        ok &= hasAtLeastTips( "tree-properties.xml", 8 );
        ok &= treePropertiesDemoOk( "tree-properties.xml" );

        // infer ancestor taxonomies: six real-species tips (rank 'species'), NO taxonomy on the internal nodes,
        // ready for Analysis > Infer Ancestor Taxonomies (which resolves the tips online and fills the internals)
        ok &= hasAtLeastTips( "infer-ancestor-taxonomies.xml", 6 );
        ok &= hasRank( "infer-ancestor-taxonomies.xml", "species" );
        ok &= internalNodesHaveNoTaxonomy( "infer-ancestor-taxonomies.xml" );

        // gene duplication / speciation demo: a gene-family tree whose tips carry species-rank taxonomy, with at least
        // one species appearing on >1 tip (a paralog) -- the shape that makes "Infer Duplications & Speciations (using
        // NCBI taxonomy)" recover a gene duplication
        ok &= hasAtLeastTips( "gene-duplication.xml", 6 );
        ok &= hasRank( "gene-duplication.xml", "species" );
        ok &= hasParalogSpecies( "gene-duplication.xml" );

        // BEAST / BEAST X output: a NEXUS tree whose [&...] annotations parse into HPD date intervals (Node Age
        // Bars), posterior confidences (support), and a numeric beast:rate property (Color-by)
        ok &= beastAnnotationsOk( "beast-annotations.nex" );
        // the Time | Div pair: the same tree with a clock rate on every branch (offered the switch) and with one
        // rate taken out (not offered it)
        ok &= beastRatePairOk( "beast-annotations.nex", "beast-rate-missing.nex" );
        ok &= beastAnnotationsOk( "beast-rate-missing.nex" ); // ...and everything else is read as in its twin
        // the joint rule, "both layouts can state every branch": a twin with one DATE taken out, and one with one
        // recorded DIVERGENCE taken out -- each the same tree as its original, neither offered the switch
        ok &= twinWithOneDatumOutOk( "beast-annotations.nex", "beast-date-missing.nex", "isolate_B", true, 9 );
        ok &= beastAnnotationsOk( "beast-date-missing.nex" );
        ok &= twinWithOneDatumOutOk( "nextstrain-nexus.nex", "nextstrain-div-missing.nex", "A/Dakar/8/2016", false, 12 );
        ok &= divSpellingOk( "nextstrain-nexus.nex", "nextstrain-div-spelling.nex" );
        // three more trees that are not offered the switch, each beast-annotations.nex with one thing changed
        ok &= notOfferedTwinOk( "beast-length-missing.nex", 8, 7, 8, false, BranchLengthLayout.DIVERGENCE_SOURCE.CLOCK_RATE );
        ok &= notOfferedTwinOk( "beast-rates-zero.nex", 8, 8, 8, true, BranchLengthLayout.DIVERGENCE_SOURCE.CLOCK_RATE );
        ok &= notOfferedTwinOk( "beast-rate-spelling.nex", 8, 8, 8, true, BranchLengthLayout.DIVERGENCE_SOURCE.NONE );
        ok &= rateSpellingOk( "beast-rate-spelling.nex" ) && ratesZeroOk( "beast-rates-zero.nex" );
        // the file's lengths are not the gaps between its heights: time is the tree that was opened
        ok &= lengthsNotHeightsOk( "beast-lengths-not-heights.nex" );
        ok &= beastAnnotationsOk( "beast-lengths-not-heights.nex" );
        // a node dated before its parent: time keeps the sign, divergence draws it at 0
        ok &= negativeSpanOk( "beast-negative-span.nex" );
        ok &= beastAnnotationsOk( "beast-negative-span.nex" );
        // what Nextstrain / TreeTime / MrBayes really write, each read exactly as File > Open reads it
        ok &= nextstrainNexusOk( "nextstrain-nexus.nex" );
        // the clock plot, and its twin sampled on one date (Time | Div offered, no plot)
        ok &= clockPlotPairOk( "clock-plot.nex", "clock-plot-one-date.nex" );
        // the root-to-tip kind: a divergence tree whose tips alone are dated, and its twin with one tip undated
        ok &= rootToTipPairOk( "root-to-tip.xml", "root-to-tip-tip-undated.xml" );
        // the best clock root: a tree rooted in the wrong place, and its twin with no clock root to move to
        ok &= bestClockRootPairOk( "best-clock-root.xml", "best-clock-root-none.xml" );
        ok &= treeTimePairOk( "treetime-nexus.nex", "treetime-divergence.nex" );
        ok &= treeTimeNewickOk( "treetime-tree.nwk" );
        ok &= mrBayesConsensusOk( "mrbayes-consensus.con.tre" );
        // a TreeAnnotator MCC tree whose tip labels carry the sampling dates: its heights open as calendar dates
        ok &= beastTipDatesOk( "beast-tip-dates.nex" );
        // a plain Newick time tree and its divergence twin: identical shape and labels, only the unit differs
        ok &= newickTimeTreePairOk( "newick-time-tree.nwk", "newick-divergence-tree.nwk" );

        // ancestral-state pie charts: a discrete-trait posterior (beast:location_set + _set_prob) on the internal
        // nodes, so the pie feature has a trait with a parseable multi-state distribution
        ok &= hasAncestralStateTrait( "ancestral-pie-charts.xml", "location" );

        // create tanglegram: a linked PAIR of trees over the same eight taxa (different topologies) -- every tip of
        // one must link to a tip of the other on the scientific-name key (a fully-connected, crossing tanglegram)
        ok &= hasAtLeastTips( "tanglegram-tree-a.xml", 8 );
        ok &= hasAtLeastTips( "tanglegram-tree-b.xml", 8 );
        ok &= tanglegramPairLinks( "tanglegram-tree-a.xml", "tanglegram-tree-b.xml" );
        // a categorical 'clade' group per tip, so the tanglegram's connectors can be coloured by clade
        ok &= hasCategoricalRef( "tanglegram-tree-a.xml", "data:clade" );
        // cross-field tanglegram: a gene tree (accession names, species in the taxonomy) + a species tree (species
        // names) -- the same species in DIFFERENT fields, so they link only on per-tree fields (sci-name <-> node-name)
        ok &= hasAtLeastTips( "tanglegram-gene-tree.xml", 8 );
        ok &= hasAtLeastTips( "tanglegram-species-tree.xml", 8 );
        ok &= tanglegramCrossFieldLinks( "tanglegram-gene-tree.xml", "tanglegram-species-tree.xml" );
        // association tanglegram: a host tree + a parasite tree whose tip names share NOTHING, linked through a
        // two-column mapping file -- so linkByAssociation fully connects them while a value join links nothing
        ok &= hasAtLeastTips( "tanglegram-host-tree.xml", 6 );
        ok &= hasAtLeastTips( "tanglegram-parasite-tree.xml", 6 );
        ok &= tanglegramAssociationLinks( "tanglegram-host-tree.xml", "tanglegram-parasite-tree.xml",
                                          "tanglegram-association.tsv" );
        // geologic time axis: a dated dinosaur phylogram (branch lengths = time in Ma; internal nodes carry a
        // <date>), detected as a DATED time tree, with extant tips at age 0 -- so the geologic time axis maps ages
        // exactly and the Cretaceous/Jurassic/Triassic period bands render beneath it
        ok &= hasBranchLengths( "dinosaur-time-tree.xml" );
        ok &= hasAtLeastTips( "dinosaur-time-tree.xml", 7 );
        ok &= isDetectedTimeTree( "dinosaur-time-tree.xml", AptxUtil.TIME_TREE_KIND.DATED );
        // stage-level geologic axis: an all-extinct Late Cretaceous clade whose whole span (66 - 100 Ma) sits inside
        // ONE Series, so the axis drops a rank and bands Epoch over STAGE. If the demo ever grew past two Series the
        // stage band would silently disappear, which is the whole point of the file -- so pin the window.
        ok &= hasBranchLengths( "late-cretaceous-stages.xml" );
        ok &= hasAtLeastTips( "late-cretaceous-stages.xml", 6 );
        ok &= isDetectedTimeTree( "late-cretaceous-stages.xml", AptxUtil.TIME_TREE_KIND.DATED );
        ok &= allExternalDatesAtLeast( "late-cretaceous-stages.xml", 60.0 ); // fossil-only: nothing reaches 0 Ma
        ok &= spansOneOrTwoSeries( "late-cretaceous-stages.xml" );
        // fossil range bars: a dated equid tree whose TIPS carry a <date> min/max (FAD/LAD) stratigraphic range --
        // the "Fossil Range Bars (FAD/LAD)" overlay draws each tip's known duration
        ok &= hasBranchLengths( "fossil-range-bars.xml" );
        ok &= hasAtLeastTips( "fossil-range-bars.xml", 5 );
        ok &= isDetectedTimeTree( "fossil-range-bars.xml", AptxUtil.TIME_TREE_KIND.DATED );
        ok &= hasExternalDateInterval( "fossil-range-bars.xml" );
        // fossil-only geologic alignment: an all-extinct ammonite tree whose youngest tips die at the K-Pg (66 Ma),
        // so NO tip reaches the present -- the geologic axis must align to the branches (maxDist < rootAge)
        ok &= hasBranchLengths( "ammonite-time-tree.xml" );
        ok &= hasAtLeastTips( "ammonite-time-tree.xml", 5 );
        ok &= isDetectedTimeTree( "ammonite-time-tree.xml", AptxUtil.TIME_TREE_KIND.DATED );
        ok &= hasExternalDateInterval( "ammonite-time-tree.xml" );
        ok &= allExternalDatesAtLeast( "ammonite-time-tree.xml", 60.0 ); // fossil-only: every tip older than 60 Ma
        // deep-time geologic axis: a dated tree of life reaching into the Archean (oldest <date> > 2500 Ma), so the
        // geologic axis adapts to the coarse Eon/Era band pair -- the Precambrian is banded, not blank
        ok &= hasBranchLengths( "tree-of-life-deep-time.xml" );
        ok &= hasAtLeastTips( "tree-of-life-deep-time.xml", 8 );
        ok &= isDetectedTimeTree( "tree-of-life-deep-time.xml", AptxUtil.TIME_TREE_KIND.DATED );
        ok &= oldestDateAtLeast( "tree-of-life-deep-time.xml", 2500.0 );
        // calendar time axis: a tip-dated SARS-CoV-2 tree whose <date> values are CALENDAR YEARS (2019.98..2022.5) --
        // detected DATED, and the max date (the most-recent tip = the present) is a plausible calendar year
        ok &= hasBranchLengths( "sars-cov-2-time-tree.xml" );
        ok &= hasAtLeastTips( "sars-cov-2-time-tree.xml", 7 );
        ok &= isDetectedTimeTree( "sars-cov-2-time-tree.xml", AptxUtil.TIME_TREE_KIND.DATED );
        ok &= oldestDateAtLeast( "sars-cov-2-time-tree.xml", 2000.0 );
        // Auspice / Nextstrain v2 JSON: a synthetic nCoV dataset -- parses via the AuspiceJsonParser, is a dated
        // (calendar) tree, and carries a discrete 'region' trait with per-node confidence (-> ancestral-state pies)
        ok &= auspiceDemoOk( "nextstrain-ncov.json" );
        // Extract Dates from Labels: the tips carry the date in the LABEL (no structured <date>), and a strict
        // majority parse via TipDateExtractor -- so Tools > Extract Dates from Labels has work to do
        ok &= dateInLabelsDemoOk( "date-in-labels.xml" );
        // GUARD: no demo tree carries an aptx: property on a NODE -- Archaeopteryx app state (import profile,
        // time-axis config, ...) must ride the PHYLOGENY level (a <property applies_to="phylogeny">), never node data
        ok &= noDemoCarriesNodeLevelAptxProperty();
        return ok;
    }

    /** No committed demo {@code .xml} carries an {@code aptx:}-prefixed property on any NODE: app state belongs at the
     *  PHYLOGENY level (a {@code <property applies_to="phylogeny">}, auto-hidden from displays), so a node-level
     *  {@code aptx:} property would be an accidental-write regression. */
    private static boolean noDemoCarriesNodeLevelAptxProperty() {
        final File[] xmls = new File( DEMO_DIR ).listFiles( ( d, name ) -> name.endsWith( ".xml" ) );
        if ( xmls == null ) {
            return note( "could not list the demo directory " + DEMO_DIR );
        }
        boolean ok = true;
        for( final File f : xmls ) {
            final Phylogeny phy = load( f.getName() );
            if ( phy == null ) {
                ok = false;
                continue;
            }
            for( final PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext(); ) {
                final PropertiesList pl = it.next().getNodeData().getProperties();
                if ( pl != null ) {
                    for( final Property p : pl.getProperties() ) {
                        // (an event on a branch is the tree's DATA, the one aptx: ref a node may carry)
                        if ( ( p.getRef() != null ) && p.getRef().startsWith( "aptx:" )
                                && !( Rerooting.BRANCH_EVENT_REF.equals( p.getRef() )
                                        && ( p.getAppliesTo() == Property.AppliesTo.PARENT_BRANCH ) ) ) {
                            ok = note( f.getName() + " carries a NODE-level aptx: property (" + p.getRef()
                                    + ") -- app state must be a phylogeny-level <property applies_to=\"phylogeny\">" );
                        }
                    }
                }
            }
        }
        return ok;
    }

    /** The date-in-labels demo has &ge;10 tips whose LABELS carry a parseable date but which have NO structured
     *  {@code <date>} yet -- exactly what the Extract-Dates-from-Labels tool consumes. */
    private static boolean dateInLabelsDemoOk( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return note( file_name + " is missing / unparseable" );
        }
        if ( phy.getNumberOfExternalNodes() < 10 ) {
            return note( file_name + " must have >= 10 tips, has " + phy.getNumberOfExternalNodes() );
        }
        for ( final PhylogenyNode ext : phy.getExternalNodes() ) {
            if ( ext.getNodeData().isHasDate() ) {
                return note( file_name + " tips must NOT carry a structured <date> (the tool extracts it from the label)" );
            }
        }
        if ( !org.forester.archaeopteryx.tools.TipDateExtractor.mostLabelsHaveDates( phy ) ) {
            return note( file_name + " tip labels must carry parseable dates" );
        }
        return true;
    }

    /** The host/parasite demo trees (whose tip names share nothing) fully link through the association file, and a
     *  plain value join links nothing -- exactly the parasite-vs-host case the association feature exists for. */
    private static boolean tanglegramAssociationLinks( final String host_file, final String parasite_file,
                                                       final String assoc_file ) {
        final Phylogeny hosts = load( host_file );
        final Phylogeny lice = load( parasite_file );
        if ( ( hosts == null ) || ( lice == null ) ) {
            return false;
        }
        final java.util.Map<String, java.util.List<String>> assoc;
        try {
            assoc = TanglegramAssociation
                    .parse( java.nio.file.Files.readString( new File( DEMO_DIR + assoc_file ).toPath() ) ).leftToRight();
        }
        catch ( final Exception e ) {
            return note( "could not read association file " + assoc_file + ": " + e.getMessage() );
        }
        final TanglegramLinker.Result r = TanglegramLinker.linkByAssociation( hosts, lice,
                                                                              TanglegramLinker.LinkField.NODE_NAME,
                                                                              TanglegramLinker.LinkField.NODE_NAME,
                                                                              assoc );
        if ( ( r.getLinks().size() < 6 ) || !r.getUnmatchedA().isEmpty() || !r.getUnmatchedB().isEmpty() ) {
            return note( host_file + "/" + parasite_file + " should fully link through " + assoc_file + "; found "
                    + r.getLinks().size() + " links, " + r.getUnmatchedA().size() + "/" + r.getUnmatchedB().size()
                    + " unmatched" );
        }
        if ( !TanglegramLinker.link( hosts, lice, TanglegramLinker.LinkField.NODE_NAME ).getLinks().isEmpty() ) {
            return note( "the host/parasite tip names should NOT value-join (the point of the association demo)" );
        }
        return true;
    }

    /** The gene/species demo pair links only when a field is chosen PER tree (gene tree's scientific name to species
     *  tree's node name): every tip matches with none unmatched, and NO single shared field links them. */
    private static boolean tanglegramCrossFieldLinks( final String gene_file, final String species_file ) {
        final Phylogeny gene = load( gene_file );
        final Phylogeny species = load( species_file );
        if ( ( gene == null ) || ( species == null ) ) {
            return false;
        }
        final TanglegramLinker.Result r = TanglegramLinker.link( gene, species,
                                                                 TanglegramLinker.LinkField.SCIENTIFIC_NAME,
                                                                 TanglegramLinker.LinkField.NODE_NAME );
        if ( ( r.getLinks().size() < 8 ) || !r.getUnmatchedA().isEmpty() || !r.getUnmatchedB().isEmpty() ) {
            return note( gene_file + " and " + species_file
                    + " should fully link on scientific-name <-> node-name; found " + r.getLinks().size() + " links, "
                    + r.getUnmatchedA().size() + "/" + r.getUnmatchedB().size() + " unmatched" );
        }
        // the demo only makes sense if a single shared field does NOT link them (else per-tree fields aren't needed)
        if ( !TanglegramLinker.link( gene, species, TanglegramLinker.LinkField.NODE_NAME ).getLinks().isEmpty()
                || !TanglegramLinker.link( gene, species, TanglegramLinker.LinkField.SCIENTIFIC_NAME ).getLinks()
                        .isEmpty() ) {
            return note( gene_file + "/" + species_file + " should NOT link on any single shared field (the point of "
                    + "the cross-field demo)" );
        }
        return true;
    }

    /** Every tip of one tanglegram demo tree links to a tip of the other on the scientific-name key (no tip left
     *  unmatched), so the Create Tanglegram demo shows a fully-connected, crossing tanglegram. */
    private static boolean tanglegramPairLinks( final String a_file, final String b_file ) {
        final Phylogeny a = load( a_file );
        final Phylogeny b = load( b_file );
        if ( ( a == null ) || ( b == null ) ) {
            return false;
        }
        final TanglegramLinker.Result r = TanglegramLinker.link( a, b, TanglegramLinker.LinkField.SCIENTIFIC_NAME );
        if ( r.getLinks().size() < 8 ) {
            return note( a_file + " and " + b_file + " should share >= 8 scientific-name links, found "
                    + r.getLinks().size() );
        }
        if ( !r.getUnmatchedA().isEmpty() || !r.getUnmatchedB().isEmpty() ) {
            return note( "tanglegram demo pair should leave no tip unmatched (a: " + r.getUnmatchedA().size()
                    + ", b: " + r.getUnmatchedB().size() + ")" );
        }
        return true;
    }

    /** The ancestral-pie demo offers {@code trait} (a beast:&lt;trait&gt;_set_prob property) AND at least one internal
     *  node has a real multi-state (&ge;2) distribution, so a pie with several wedges is demonstrable. */
    private static boolean hasAncestralStateTrait( final String file_name, final String trait ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        if ( !TreePanelUtil.ancestralStateTraits( phy ).contains( trait ) ) {
            return note( file_name + " must offer ancestral-state trait '" + trait + "' (beast:" + trait
                    + "_set_prob on the internal nodes)" );
        }
        for( final Iterator<PhylogenyNode> it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( !n.isExternal() && ( TreePanelUtil.stateDistribution( n, trait ).size() >= 2 ) ) {
                return true;
            }
        }
        return note( file_name + " must have an internal node with a >=2-state distribution for '" + trait + "'" );
    }

    private static boolean hasInternalConfidence( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        for( final Iterator<PhylogenyNode> it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( !n.isExternal() && !n.getBranchData().getConfidences().isEmpty() ) {
                return true;
            }
        }
        return note( file_name + " must carry an internal-node confidence value (for the dim-the-numbers demo)" );
    }

    private static boolean tipsContaining( final String file_name, final String token, final int min_matches ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        int matches = 0;
        for( final PhylogenyNode leaf : phy.getExternalNodes() ) {
            if ( ( leaf.getName() != null ) && leaf.getName().contains( token ) ) {
                ++matches;
            }
        }
        if ( matches < min_matches ) {
            return note( file_name + " must have at least " + min_matches + " tips whose name contains '" + token
                    + "' (a searchable subset for the emphasis demo), found " + matches );
        }
        return true;
    }

    /** The demo tree is detected as the expected kind of time tree (auto-label vs offer vs none). */
    private static boolean isDetectedTimeTree( final String file_name, final AptxUtil.TIME_TREE_KIND expected ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        final AptxUtil.TIME_TREE_KIND got = AptxUtil.detectTimeTree( phy );
        if ( got != expected ) {
            return note( file_name + " must be detected as " + expected + " time tree, was " + got );
        }
        return true;
    }

    /** At least one tip carries the given node {@code shape} (round-trips the shape string through phyloXML). */
    private static boolean hasNodeShape( final String file_name, final NodeVisualData.NodeShape shape ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        for ( final PhylogenyNode n : phy.getExternalNodes() ) {
            final NodeVisualData vis = n.getNodeData().getNodeVisualData();
            if ( ( vis != null ) && ( vis.getShape() == shape ) ) {
                return true;
            }
        }
        return note( file_name + " must have a tip with node shape " + shape );
    }

    /** At least {@code min} tips carry a non-empty per-node visual style ({@link NodeVisualData}). */
    private static boolean hasNodeVisualStyle( final String file_name, final int min ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        int styled = 0;
        for ( final PhylogenyNode n : phy.getExternalNodes() ) {
            final NodeVisualData vis = n.getNodeData().getNodeVisualData();
            if ( ( vis != null ) && !vis.isEmpty() ) {
                styled++;
            }
        }
        if ( styled < min ) {
            return note( file_name + " must have at least " + min + " tips with a visual style; found " + styled );
        }
        return true;
    }

    /** The alignment demo: enough tips, they carry aligned molecular sequences, and all aligned rows are the same
     *  length (a real alignment) with a reasonable number of columns. */
    /** At least {@code min} tips whose name is at least {@code chars} long -- what makes the labels a real
     *  competitor for the width rather than a token one. */
    private static boolean hasLongTipLabels( final String file_name, final int chars ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        int long_ones = 0;
        for( final PhylogenyNode ext : phy.getExternalNodes() ) {
            if ( ( ext.getName() != null ) && ( ext.getName().length() >= chars ) ) {
                ++long_ones;
            }
        }
        if ( long_ones < phy.getNumberOfExternalNodes() ) {
            return note( file_name + " every tip label must be at least " + chars + " characters, only " + long_ones
                    + " of " + phy.getNumberOfExternalNodes() + " are" );
        }
        return true;
    }

    /**
     * The nest demo: a run of internal branches short enough that their centred support numbers must overlap,
     * AND the contrasting roomy branches -- one of them of length exactly zero, whose number the auto-hide must
     * keep because nothing is beside it.
     */
    private static boolean zeroLengthNestOk( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        int nested = 0;
        boolean exact_zero_with_support = false;
        for( final PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( n.isRoot() ) {
                continue;
            }
            final boolean has_support = n.getBranchData().isHasConfidences();
            if ( !n.isExternal() && has_support && ( n.getDistanceToParent() > 0 )
                    && ( n.getDistanceToParent() < 0.001 ) ) {
                ++nested;
            }
            if ( has_support && ( n.getDistanceToParent() == 0.0 ) ) {
                exact_zero_with_support = true;
            }
        }
        if ( nested < 10 ) {
            return note( file_name + " must carry at least 10 near-zero internal branches WITH support (the nest), "
                    + "got " + nested );
        }
        if ( !exact_zero_with_support ) {
            return note( file_name + " must also carry a branch of length EXACTLY zero with a support value -- the "
                    + "case whose number must be KEPT (zero is a value, not an absence)" );
        }
        return true;
    }

    /** The radial-labels pair: both a single radiation of NAMED tips (every branch a tip of the root with a name and
     *  a length), the crowded one at least five times the size of the one that fits. */
    private static boolean radialLabelsPairOk( final String fit_name, final String crowded_name ) {
        final Phylogeny fit = load( fit_name );
        final Phylogeny crowded = load( crowded_name );
        if ( ( fit == null ) || ( crowded == null ) ) {
            return false;
        }
        for( final Phylogeny phy : new Phylogeny[] { fit, crowded } ) {
            final String name = ( phy == fit ) ? fit_name : crowded_name;
            for( final PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext(); ) {
                final PhylogenyNode n = it.next();
                if ( n.isRoot() ) {
                    continue;
                }
                if ( !n.isExternal() || ( n.getParent() != phy.getRoot() ) ) {
                    return note( name + " must be a single radiation (every branch a tip of the root)" );
                }
                if ( ( n.getName() == null ) || n.getName().isEmpty() || ( n.getDistanceToParent() <= 0 ) ) {
                    return note( name + " must name every tip and give it a length (tip " + n.getId() + ")" );
                }
            }
        }
        final int f = fit.getNumberOfExternalNodes(), c = crowded.getNumberOfExternalNodes();
        if ( ( f < 8 ) || ( c < ( 5 * f ) ) ) {
            return note( "the crowded radiation must be at least five times the one that fits (" + f + " vs " + c
                    + " tips)" );
        }
        return true;
    }

    /** The numbers-and-names pair: 16 pairs of named tips each, every pair's branch with two support values and a
     *  length -- at most 0.005 in the one whose numbers give way, at least 0.3 in the twin -- and NOTHING else
     *  different between the two files. */
    private static boolean numbersAndNamesPairOk( final String gives_way_name, final String keeps_name ) {
        final Phylogeny gives_way = load( gives_way_name );
        final Phylogeny keeps = load( keeps_name );
        if ( ( gives_way == null ) || ( keeps == null ) ) {
            return false;
        }
        if ( ( gives_way.getNumberOfExternalNodes() != 32 ) || ( keeps.getNumberOfExternalNodes() != 32 )
                || ( gives_way.getNodeCount() != keeps.getNodeCount() ) ) {
            return note( gives_way_name + " and " + keeps_name + " must both hold 16 pairs of tips in the same tree" );
        }
        int pairs = 0;
        final PhylogenyNodeIterator a = gives_way.iteratorPreorder(), b = keeps.iteratorPreorder();
        while ( a.hasNext() ) {
            final PhylogenyNode x = a.next(), y = b.next();
            if ( !x.getName().equals( y.getName() ) || ( x.getNumberOfDescendants() != y.getNumberOfDescendants() ) ) {
                return note( gives_way_name + " and " + keeps_name + " must be the same tree, node for node" );
            }
            final boolean pair = x.getNumberOfDescendants() == 2;
            if ( pair ) {
                ++pairs;
                if ( ( x.getBranchData().getConfidences().size() != 2 ) || ( y.getBranchData().getConfidences().size() != 2 ) ) {
                    return note( "every pair's branch must carry two support values in both files" );
                }
                if ( ( x.getDistanceToParent() <= 0 ) || ( x.getDistanceToParent() > 0.005 ) || ( y.getDistanceToParent() < 0.3 ) ) {
                    return note( "a pair's branch must be at most 0.005 long in " + gives_way_name + " ("
                            + x.getDistanceToParent() + ") and at least 0.3 in " + keeps_name + " (" + y.getDistanceToParent()
                            + ")" );
                }
            }
            else if ( !x.isRoot() && ( x.getDistanceToParent() != y.getDistanceToParent() ) ) {
                return note( "the two files may differ in the pairs' branch lengths only (" + x.getName() + ")" );
            }
            if ( x.isExternal() && ( ( x.getName() == null ) || x.getName().isEmpty() ) ) {
                return note( "every tip must be named: the names are what the numbers give way to" );
            }
        }
        return ( pairs == 16 ) || note( "16 pairs expected, found " + pairs );
    }

    /** The radial-numbers pair: both a single radiation (every branch a tip of the root, every branch with a length),
     *  the crowded one at least three times the size of the one that fits. */
    private static boolean radialNumbersPairOk( final String fit_name, final String crowded_name ) {
        final Phylogeny fit = load( fit_name );
        final Phylogeny crowded = load( crowded_name );
        if ( ( fit == null ) || ( crowded == null ) ) {
            return false;
        }
        for( final Phylogeny phy : new Phylogeny[] { fit, crowded } ) {
            final String name = ( phy == fit ) ? fit_name : crowded_name;
            for( final PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext(); ) {
                final PhylogenyNode n = it.next();
                if ( n.isRoot() ) {
                    continue;
                }
                if ( !n.isExternal() || ( n.getParent() != phy.getRoot() ) ) {
                    return note( name + " must be a single radiation (every branch a tip of the root)" );
                }
                if ( n.getDistanceToParent() <= 0 ) {
                    return note( name + " must carry a length on every branch (" + n.getName() + " has none)" );
                }
            }
        }
        final int f = fit.getNumberOfExternalNodes(), c = crowded.getNumberOfExternalNodes();
        if ( ( f < 8 ) || ( c < ( 3 * f ) ) ) {
            return note( "the crowded radiation must be at least three times the one that fits (" + f + " vs " + c
                    + " tips)" );
        }
        return true;
    }

    /**
     * Every generated demo in forester/demo is byte-identical to what {@code DemoTreeGenerator} writes today.
     * <p>
     * A demo FILE can fall behind its GENERATOR: 0.11.163 shipped sequence-logo.xml with a description its
     * generator no longer wrote ("carries no information", of a twelve-way column that still holds 17% of the
     * band), because the generator was edited after the last regeneration and both went into one commit. The
     * generator is deterministic (measured: two runs, identical bytes), so this is a plain comparison, and a stale
     * file fails BY NAME with the one thing to do about it.
     */
    private static boolean demosAreFreshOk() {
        File scratch = null;
        try {
            scratch = java.nio.file.Files.createTempDirectory( "aptx-demo-fresh" ).toFile();
            final File out = new File( scratch, "forester/demo" );
            if ( !out.mkdirs() ) {
                return note( "could not create a scratch demo directory at " + out );
            }
            org.forester.demo.DemoTreeGenerator.writeAllQuietly( out ); // its per-file lines are for the command line
            final File[] generated = out.listFiles();
            if ( ( generated == null ) || ( generated.length < 20 ) ) {
                return note( "expected the generator to write at least 20 demos, got "
                        + ( ( generated == null ) ? 0 : generated.length ) );
            }
            boolean ok = true;
            final java.util.Set<String> generated_names = new java.util.HashSet<String>();
            for( final File f : generated ) {
                generated_names.add( f.getName() );
                final File shipped = new File( DEMO_DIR + f.getName() );
                if ( !shipped.exists() ) {
                    ok = note( f.getName() + " is generated but not shipped in forester/demo" ) && ok;
                    continue;
                }
                // compared blind to the line ending: the writer uses the platform's, the shipped files are LF
                if ( !unixLines( f ).equals( unixLines( shipped ) ) ) {
                    ok = note( f.getName() + " in forester/demo is not what DemoTreeGenerator writes now: regenerate "
                            + "(run org.forester.demo.DemoTreeGenerator from the repository root) and ship the result" )
                            && ok;
                }
            }
            // ...and the other direction: a demo the generator STOPPED writing (renamed, removed) would otherwise
            // stay behind in forester/demo, with its README row, and never be noticed -- the class of stale
            // artefact this test exists for (a review find, 2026-09-27). The few hand-authored files are named.
            final File[] shipped_all = new File( DEMO_DIR ).listFiles();
            if ( shipped_all != null ) {
                for( final File s : shipped_all ) {
                    if ( s.getName().startsWith( "." ) || generated_names.contains( s.getName() )
                            || HAND_AUTHORED_DEMOS.contains( s.getName() ) ) {
                        continue;
                    }
                    ok = note( s.getName() + " ships in forester/demo but DemoTreeGenerator does not write it: remove it "
                            + "(and its README row), restore its generator, or name it in HAND_AUTHORED_DEMOS if it "
                            + "really is hand-made" ) && ok;
                }
            }
            return ok;
        }
        catch ( final Exception e ) {
            return note( "could not regenerate the demos to compare: " + e );
        }
        finally {
            // the whole scratch tree, whichever way the comparison ended: the generator writes dozens of files into
            // two nested directories, and a run that only deleted the files left the directories behind (a review
            // find, 2026-09-25)
            if ( scratch != null ) {
                deleteTree( scratch );
            }
        }
    }

    /** The shipped demo files that no generator writes -- real data and the catalogue -- so the freshness check
     *  can name an orphan without naming these. */
    private static final java.util.Set<String> HAND_AUTHORED_DEMOS = new java.util.HashSet<String>(
            java.util.Arrays.asList( "README.md", "filoviridae-tree.xml", "nextstrain-ncov.json",
                                     // Archaeopteryx.js's synthetic genome-regions file, byte for byte (the joint
                                     // fixture, forester/test_data/gene_contract): theirs to generate
                                     "genome-regions.xml" ) );

    /**
     * genome-regions.xml is a tree of genomes -- eleven of its twelve tips carry a region, 116 genes drawn, the
     * "Genome Regions" checkbox offered, and it is the joint fixture byte for byte; its twin genome-regions-none.xml
     * locates ONE gene on every tip, in the same grammar: every tip has a region of one, and the track is not offered.
     */
    private static boolean genomeRegionsDemosOk() {
        try {
            final Phylogeny genomes = load( "genome-regions.xml" );
            final long[] stats = GeneRegions.geneRegionStats( genomes.getExternalNodes() );
            if ( ( stats[ 0 ] != 11 ) || ( stats[ 1 ] != 116 ) || !GeneRegions.hasGenomeRegions( genomes.getExternalNodes() )
                    || !AptxUtil.scanForDataPresence( genomes ).contains( DisplayOption.SHOW_GENES ) ) {
                return note( "genome-regions.xml: 11 regions and 116 genes expected, the track offered; got "
                        + java.util.Arrays.toString( stats ) );
            }
            final File demo = new File( System.getProperty( "user.dir" ), "forester/demo/genome-regions.xml" );
            final File joint = new File( System.getProperty( "user.dir" ), "forester/test_data/gene_contract/genome_regions.xml" );
            if ( !unixLines( demo ).equals( unixLines( joint ) ) ) {
                return note( "genome-regions.xml must be the joint fixture (test_data/gene_contract), byte for byte" );
            }
            final Phylogeny none = load( "genome-regions-none.xml" );
            final long[] none_stats = GeneRegions.geneRegionStats( none.getExternalNodes() );
            if ( ( none.getNumberOfExternalNodes() != 6 ) || ( none_stats[ 0 ] != 6 ) || ( none_stats[ 1 ] != 6 )
                    || ( none_stats[ 4 ] != 0 ) ) {
                return note( "genome-regions-none.xml: six tips, each locating one gene (else 'not offered' is empty); got "
                        + java.util.Arrays.toString( none_stats ) );
            }
            if ( GeneRegions.hasGenomeRegions( none.getExternalNodes() )
                    || AptxUtil.scanForDataPresence( none ).contains( DisplayOption.SHOW_GENES ) ) {
                return note( "genome-regions-none.xml: one located gene a tip is no genome: the track must not be offered" );
            }
            return true;
        }
        catch ( final Exception e ) {
            return note( "genome-regions demos: " + e );
        }
    }

    /** The file's text with every line ending as LF, for a comparison that does not care which platform wrote it. */
    private static String unixLines( final File f ) throws java.io.IOException {
        return java.nio.file.Files.readString( f.toPath() ).replace( "\r\n", "\n" );
    }

    /** Removes {@code dir} and everything under it. A scratch tree, so a file that will not go is not a failure. */
    private static void deleteTree( final File dir ) {
        final File[] children = dir.listFiles();
        if ( children != null ) {
            for( final File c : children ) {
                deleteTree( c );
            }
        }
        dir.delete();
    }

    /**
     * The sequence-logo demo, checked against what its description claims rather than against its own existence.
     * <p>
     * A demo of a display is worthless if the data does not exercise the display -- the auto-hide demo shipped once
     * with seventeen tips and suppressed nothing at all. So this asserts the four columns that carry the lesson:
     * one at FULL information (a single letter filling the band), one GRADED (a tall letter over a short one), one
     * conserved but HALF GAPPED (full letter, half height -- the rule that gaps scale a stack instead of joining
     * it), and one ALL GAP (nothing drawn, which must not look like zero conservation).
     */
    private static boolean sequenceLogoDemoOk( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        final java.util.List<String> rows = new java.util.ArrayList<String>();
        for( final PhylogenyNode ext : phy.getExternalNodes() ) {
            if ( ext.getNodeData().isHasSequence()
                    && ext.getNodeData().getSequence().isMolecularSequenceAligned() ) {
                rows.add( ext.getNodeData().getSequence().getMolecularSequence() );
            }
        }
        if ( rows.size() < 8 ) {
            return note( file_name + " needs at least 8 aligned rows for a logo to mean anything, has "
                    + rows.size() );
        }
        final int len = rows.get( 0 ).length();
        final MsaConservation c = MsaConservation.compute( rows, len, false );
        boolean full = false, graded = false, half_gapped = false, all_gap = false;
        for( int col = 0; col < len; col++ ) {
            final char[] res = c.stackResiduesAt( col );
            final double h = c.informationAt( col );
            if ( ( res.length == 1 ) && ( h > 0.99 ) ) {
                full = true;
            }
            // one residue, yet well under full height: the column is gapped, not variable
            if ( ( res.length == 1 ) && ( h > 0.3 ) && ( h < 0.7 ) ) {
                half_gapped = true;
            }
            // two or more letters of clearly DIFFERENT heights -- what makes the stacking order readable
            if ( ( res.length >= 2 ) && ( c.stackFractionsAt( col )[ 0 ] > ( 2 * c.stackFractionsAt( col )[ 1 ] ) ) ) {
                graded = true;
            }
            if ( res.length == 0 ) {
                all_gap = true;
            }
        }
        boolean ok = true;
        if ( !full ) {
            ok = note( file_name + " has no fully conserved column, so the logo never fills the band" );
        }
        if ( !graded ) {
            ok = note( file_name + " has no column with a tall letter over a clearly shorter one" );
        }
        if ( !half_gapped ) {
            ok = note( file_name + " has no conserved-but-gapped column, so it never shows that gaps scale the "
                    + "stack rather than joining it" );
        }
        if ( !all_gap ) {
            ok = note( file_name + " has no all-gap column, so it never shows that 'no data' draws nothing" );
        }
        return ok;
    }

    private static boolean alignmentDemoOk( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        if ( phy.getNumberOfExternalNodes() < 6 ) {
            return note( file_name + " must have at least 6 tips" );
        }
        if ( !AptxUtil.hasAlignedSequences( phy ) ) {
            return note( file_name + " must carry aligned molecular sequences (the alignment)" );
        }
        int len = -1;
        for ( final PhylogenyNode ext : phy.getExternalNodes() ) {
            if ( ext.getNodeData().isHasSequence() && ext.getNodeData().getSequence().isMolecularSequenceAligned() ) {
                final String mol = ext.getNodeData().getSequence().getMolecularSequence();
                if ( len < 0 ) {
                    len = mol.length();
                }
                else if ( mol.length() != len ) {
                    return note( file_name + " aligned rows must all be the same length (it is an alignment)" );
                }
            }
        }
        if ( len < 10 ) {
            return note( file_name + " alignment must have at least 10 columns" );
        }
        return true;
    }

    /** The tree-properties demo lights up every section of the Tree Properties window. */
    private static boolean treePropertiesDemoOk( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        final TreePropertiesDraft d = TreePropertiesDraft.from( phy );
        if ( d.name.isEmpty() || d.description.isEmpty() || d.idValue.isEmpty() || d.idProvider.isEmpty()
                || d.type.isEmpty() || d.distanceUnit.isEmpty() ) {
            return note( file_name + " needs every tree-level field set (name, description, id + provider, type, unit): " + d );
        }
        final java.util.List<TreeFacts.Group> groups = TreeFacts.compute( phy, null, false, null );
        final java.util.Set<String> titles = new java.util.HashSet<>();
        for( final TreeFacts.Group g : groups ) {
            titles.add( g.title );
        }
        for( final String want : new String[] { TreeFacts.STRUCTURE, TreeFacts.BRANCH_LENGTHS,
                "Support values (bootstrap)", "Support values (probability)", TreeFacts.COVERAGE } ) {
            if ( !titles.contains( want ) ) {
                return note( file_name + " must produce the \"" + want + "\" section, got " + titles );
            }
        }
        TreeFacts.Group structure = null, lengths = null, coverage = null;
        for( final TreeFacts.Group g : groups ) {
            if ( g.title.equals( TreeFacts.STRUCTURE ) ) {
                structure = g;
            }
            else if ( g.title.equals( TreeFacts.BRANCH_LENGTHS ) ) {
                lengths = g;
            }
            else if ( g.title.equals( TreeFacts.COVERAGE ) ) {
                coverage = g;
            }
        }
        if ( "fully binary".equals( structure.value( "Branching" ) ) ) {
            return note( file_name + " needs a polytomy" );
        }
        if ( lengths.value( "Zero-length" ) == null ) {
            return note( file_name + " needs a zero-length branch" );
        }
        if ( ( coverage.value( "Events" ) == null ) || ( coverage.value( "Distributions" ) == null )
                || !coverage.value( "Dates" ).contains( "internal" ) || coverage.value( "Taxonomy" ).startsWith( "0 " )
                || coverage.value( "Taxonomy" ).contains( "100%" ) ) {
            return note( file_name + " needs mixed coverage: an event, a distribution, internal dates, and SOME "
                    + "(not all) tips with taxonomy; got " + coverage.facts );
        }
        return true;
    }

    /**
     * saved-figure.xml: the tree carries what every load-time guess looks for, and its saved figure names each
     * guessed setting the other way (an aligned phylogram, every switch off). saved-figure-none.xml: the same tree
     * without a figure. What the two OPEN as is SavedFigureWinsTest's (it needs a window).
     */
    private static boolean savedFigureDemosOk() {
        final Phylogeny fig = load( "saved-figure.xml" );
        final Phylogeny none = load( "saved-figure-none.xml" );
        if ( ( fig == null ) || ( none == null ) ) {
            return false;
        }
        for( final Phylogeny t : new Phylogeny[] { fig, none } ) {
            final String f = ( t == fig ) ? "saved-figure.xml" : "saved-figure-none.xml";
            final org.forester.phylogeny.data.BranchData first = t.getFirstExternalNode().getBranchData();
            if ( !AptxUtil.isHasAtLeastOneBranchLengthLargerThanZero( t ) || !AptxUtil.isMostlyMeasuredForPhylogram( t )
                    || !AptxUtil.isHasAtLeastOneBranchWithSupportValues( t ) || !AptxUtil.isHasAtLeastNodeWithEvent( t )
                    || ( first.getBranchColor() == null ) || ( first.getBranchWidth() == null )
                    || ( first.getBranchWidth().getValue() == org.forester.phylogeny.data.BranchWidth.BRANCH_WIDTH_DEFAULT_VALUE )
                    || !AptxUtil.isHasAtLeastOneNodeWithDomainArchitecture( t ) || !AptxUtil.hasAlignedSequences( t ) ) {
                return note( f + ": must reach every load-time guess (lengths, support, events, a colour and a width on "
                        + "the first tip, domains, an alignment)" );
            }
        }
        if ( FigureSpec.readFrom( none ) != null ) {
            return note( "saved-figure-none.xml: must carry no figure" );
        }
        final FigureSpec spec = FigureSpec.readFrom( fig );
        if ( ( spec == null ) || !"ALIGNED_PHYLOGRAM".equals( spec.get( "displaytype" ) )
                || !"RECTANGULAR".equals( spec.get( "layout" ) ) ) {
            return note( "saved-figure.xml: its figure must ask for a rectangular aligned phylogram: "
                    + ( ( spec == null ) ? null : spec.toPropertyValue() ) );
        }
        for( final DisplayOption opt : SavedFigureWinsTest.GUESSED_SWITCHES ) {
            if ( !Boolean.FALSE.equals( spec.shows( opt ) ) ) {
                return note( "saved-figure.xml: its figure must switch " + opt + " off" );
            }
        }
        final java.util.List<String> a = new java.util.ArrayList<>();
        final java.util.List<String> b = new java.util.ArrayList<>();
        fig.getExternalNodes().forEach( n -> a.add( n.getName() ) );
        none.getExternalNodes().forEach( n -> b.add( n.getName() ) );
        if ( !a.equals( b ) ) {
            return note( "saved-figure-none.xml: the same tree as saved-figure.xml, got " + b + " vs " + a );
        }
        return true;
    }

    /**
     * node-data-links.xml: each tip's Display Node Data page carries exactly the links its records name (the
     * genome accession on a protein sequence opens NCBI Nucleotide; the metadata web address links; the PDB
     * cross-references and the identifiers of the pdb_ids field open RCSB PDB, and the node menu's Open PDB offers
     * exactly those); its twin node-data-links-none.xml: data on every tip, and not one link.
     */
    private static boolean nodeDataLinksDemosOk() {
        final Phylogeny links = load( "node-data-links.xml" );
        final Phylogeny none = load( "node-data-links-none.xml" );
        if ( ( links == null ) || ( none == null ) ) {
            return false;
        }
        final java.util.Map<String, Integer> want = new java.util.LinkedHashMap<>();
        want.put( "BRCA1_HUMAN", 16 ); // name, code, id; accession; 8 cross-references (3 PDB); 3 domains; DOI
        want.put( "Guaroa_virus|AKC42486.1", 3 ); // name, id, accession
        want.put( "AAY88866", 7 ); // name, code, id, accession, 3 cross-references
        want.put( "KJ473821", 3 ); // name, id, accession
        want.put( "PP_006XHL9.4", 4 ); // name, id, accession, URI
        want.put( "MERS-CoV_EMC/2012|AFS88936.1", 3 ); // name, id, accession (the PDB identifiers: the metadata table)
        final java.util.Map<String, Integer> want_pdb = new java.util.LinkedHashMap<>(); // what Open PDB offers
        want_pdb.put( "BRCA1_HUMAN", 3 );
        want_pdb.put( "MERS-CoV_EMC/2012|AFS88936.1", 4 );
        final java.util.Map<String, Integer> got = new java.util.LinkedHashMap<>();
        for( final PhylogenyNode tip : links.getExternalNodes() ) {
            final NodeDataForm f = new NodeDataForm( tip, null, NodeDataForm.Mode.VIEW );
            got.put( tip.getName(), f.linksForTest().size() );
            if ( tip.getName().equals( "KJ473821" ) && !f.linksForTest().stream()
                    .anyMatch( l -> l[ 1 ].equals( "https://www.ncbi.nlm.nih.gov/nuccore/KJ473821" ) ) ) {
                return note( "node-data-links.xml: the genome accession on a protein sequence must open Nucleotide" );
            }
            if ( tip.getName().equals( "BRCA1_HUMAN" )
                    && !"https://www.ncbi.nlm.nih.gov/gene/672".equals( f.propertyLinkForTest( 0 ) ) ) {
                return note( "node-data-links.xml: the metadata web address must link" );
            }
            // the node menu opens pages the window links: Open Taxonomy DB, and each sequence's Open Sequence DB
            final java.util.Set<String> urls = new java.util.HashSet<>();
            f.linksForTest().forEach( l -> urls.add( l[ 1 ] ) );
            if ( !urls.contains( TreePanel.taxonomyDbUrl( tip ) ) ) {
                return note( "node-data-links.xml: " + tip.getName() + ": Open Taxonomy DB opens "
                        + TreePanel.taxonomyDbUrl( tip ) + ", which the window does not link" );
            }
            for( final org.forester.phylogeny.data.Sequence seq : tip.getNodeData().getSequences() ) {
                if ( !urls.contains( TreePanel.sequenceDbUrl( seq ) ) ) {
                    return note( "node-data-links.xml: " + tip.getName() + ": Open Sequence DB opens "
                            + TreePanel.sequenceDbUrl( seq ) + ", which the window does not link" );
                }
            }
            // Open PDB offers every PDB entry the window links -- a cross-reference's, or an identifier in the
            // metadata table -- and nothing else
            final java.util.Set<String> pdb_links = new java.util.HashSet<>();
            for( final String[] l : f.linksForTest() ) {
                if ( l[ 1 ].startsWith( NodeDataLinks.RCSB_PDB ) ) {
                    pdb_links.add( l[ 1 ] );
                }
            }
            final int rows = tip.getNodeData().isHasProperties() ? tip.getNodeData().getProperties().size() : 0;
            for( int row = 0; row < rows; ++row ) {
                for( final String[] l : f.propertyLinksForTest( row ) ) {
                    if ( l[ 1 ].startsWith( NodeDataLinks.RCSB_PDB ) ) {
                        pdb_links.add( l[ 1 ] );
                    }
                }
            }
            final java.util.Set<String> pdb_menu = new java.util.HashSet<>();
            for( final String[] e : TreePanel.pdbEntries( tip ) ) {
                pdb_menu.add( e[ 1 ] );
            }
            if ( !pdb_menu.equals( pdb_links ) ) {
                return note( "node-data-links.xml: " + tip.getName() + ": Open PDB offers " + pdb_menu
                        + ", the window links " + pdb_links );
            }
            final Integer n_pdb = want_pdb.get( tip.getName() );
            if ( pdb_menu.size() != ( ( n_pdb == null ) ? 0 : n_pdb ) ) {
                return note( "node-data-links.xml: " + tip.getName() + ": " + pdb_menu.size() + " PDB entries, expected "
                        + n_pdb );
            }
            if ( tip.getName().startsWith( "MERS-CoV" ) ) {
                final java.util.List<String> ids = new java.util.ArrayList<>();
                f.propertyLinksForTest( 0 ).forEach( l -> ids.add( l[ 0 ] + " " + l[ 1 ] ) );
                final java.util.List<String> want_ids = java.util.Arrays.asList( "4KQZ " + NodeDataLinks.RCSB_PDB + "4KQZ",
                        "4L3N " + NodeDataLinks.RCSB_PDB + "4L3N", "5X4R " + NodeDataLinks.RCSB_PDB + "5X4R",
                        "5X59 " + NodeDataLinks.RCSB_PDB + "5X59" );
                if ( !want_ids.equals( ids ) ) {
                    return note( "node-data-links.xml: the pdb_ids field must link each identifier, got " + ids );
                }
            }
        }
        if ( !want.equals( got ) ) {
            return note( "node-data-links.xml: links per tip " + got + ", expected " + want );
        }
        for( final PhylogenyNode tip : none.getExternalNodes() ) {
            final NodeDataForm f = new NodeDataForm( tip, null, NodeDataForm.Mode.VIEW );
            if ( !f.hasSectionForTest( NodeDataDraft.SEC_TAXONOMY ) && !f.hasSectionForTest( NodeDataDraft.SEC_SEQUENCES ) ) {
                return note( "node-data-links-none.xml: " + tip.getName() + " must show data (else 'no links' is empty)" );
            }
            final int rows = tip.getNodeData().isHasProperties() ? tip.getNodeData().getProperties().size() : 0;
            for( int row = 0; row < rows; ++row ) {
                if ( f.propertyLinkForTest( row ) != null ) {
                    return note( "node-data-links-none.xml: " + tip.getName() + ": metadata row " + row + " links "
                            + f.propertyLinkForTest( row ) );
                }
            }
            if ( !f.linksForTest().isEmpty() ) {
                return note( "node-data-links-none.xml: " + tip.getName() + " must link nothing, links "
                        + f.linksForTest().size() );
            }
            if ( !TreePanel.pdbEntries( tip ).isEmpty() ) {
                return note( "node-data-links-none.xml: " + tip.getName() + ": Open PDB must be greyed, offers "
                        + TreePanel.pdbEntries( tip ).size() );
            }
            if ( tip.getName().equals( "XYZ12345678" ) && !( tip.getNodeData().isHasProperties()
                    && "none".equals( tip.getNodeData().getProperties().getProperties().get( 0 ).getValue() ) ) ) {
                return note( "node-data-links-none.xml: the pdb_ids field saying none is the twin's PDB refusal" );
            }
            if ( TreePanel.taxonomyDbUrl( tip ) != null ) { // a common name or an unknown provider's id: no page
                return note( "node-data-links-none.xml: " + tip.getName() + ": Open Taxonomy DB must be greyed, opens "
                        + TreePanel.taxonomyDbUrl( tip ) );
            }
            for( final org.forester.phylogeny.data.Sequence seq : tip.getNodeData().isHasSequence()
                    ? tip.getNodeData().getSequences() : new java.util.ArrayList<org.forester.phylogeny.data.Sequence>() ) {
                if ( TreePanel.sequenceDbUrl( seq ) != null ) {
                    return note( "node-data-links-none.xml: " + tip.getName() + ": a sequence links "
                            + TreePanel.sequenceDbUrl( seq ) );
                }
            }
        }
        if ( none.getNumberOfExternalNodes() != 4 ) {
            return note( "node-data-links-none.xml: 4 tips expected" );
        }
        return true;
    }

    /**
     * node-click-targets.xml has the shape its README row quotes: 42 tips -- 20 with a 48 px ring, 20 plain, two with
     * a node size of 0 -- and every clade holds a large and a plain tip in BOTH orders. (The hit rule itself is
     * measured on this file in a real window by NodeHitTargetTest.)
     */
    private static boolean nodeClickTargetsDemoOk() {
        final Phylogeny phy = load( "node-click-targets.xml" );
        if ( phy == null ) {
            return false;
        }
        int large = 0, plain = 0, no_mark = 0;
        for( final PhylogenyNode tip : phy.getExternalNodes() ) {
            final org.forester.phylogeny.data.NodeVisualData v = tip.getNodeData().getNodeVisualData();
            final float size = ( v == null ) ? -1 : v.getSize();
            if ( tip.getName().startsWith( "large_" ) && ( size == 48 ) ) {
                ++large;
            }
            else if ( tip.getName().startsWith( "plain_" ) && ( ( v == null ) || v.isEmpty() ) ) {
                ++plain;
            }
            else if ( tip.getName().startsWith( "no_mark_" ) && ( size == 0 ) ) {
                ++no_mark;
            }
        }
        if ( ( phy.getNumberOfExternalNodes() != 42 ) || ( large != 20 ) || ( plain != 20 ) || ( no_mark != 2 ) ) {
            return note( "node-click-targets.xml: 42 tips (20 large rings of 48, 20 plain, 2 of size 0) expected, got "
                    + phy.getNumberOfExternalNodes() + " (" + large + ", " + plain + ", " + no_mark + ")" );
        }
        int both_orders = 0;
        for( final PhylogenyNode c : phy.getRoot().getDescendants() ) {
            if ( ( c.getNumberOfDescendants() == 2 ) && ( c.getChildNode( 0 ).getNumberOfDescendants() == 2 )
                    && ( c.getChildNode( 1 ).getNumberOfDescendants() == 2 )
                    && c.getChildNode( 0 ).getChildNode( 0 ).getName().startsWith( "large_" )
                    && c.getChildNode( 1 ).getChildNode( 1 ).getName().startsWith( "large_" ) ) {
                ++both_orders;
            }
        }
        if ( both_orders != 10 ) {
            return note( "node-click-targets.xml: 10 clades of (large, plain), (plain, large) expected, got " + both_orders );
        }
        return true;
    }

    /** The node-data-editor demo has the shape the editor exists for, and reads cleanly into its draft model. */
    private static boolean nodeDataEditorDemoOk( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        boolean two_sequences = false, properties = false, distribution = false, dated_event = false;
        for( final PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            final org.forester.phylogeny.data.NodeData nd = n.getNodeData();
            two_sequences |= nd.isHasSequence() && ( nd.getSequences().size() >= 2 );
            properties |= nd.isHasProperties();
            distribution |= nd.isHasDistribution() && ( nd.getDistribution().getPoints() != null )
                    && !nd.getDistribution().getPoints().isEmpty();
            dated_event |= !n.isExternal() && nd.isHasEvent() && nd.isHasDate();
            final NodeDataDraft d = NodeDataDraft.from( n );
            final java.util.List<NodeDataDraft.Problem> ps = d.validate( !n.isExternal() );
            if ( !ps.isEmpty() ) {
                return note( file_name + ": node " + n.getName() + " does not validate in the editor: " + ps.get( 0 ) );
            }
            if ( !d.copy().writeTo( n, d ).isEmpty() ) {
                return note( file_name + ": an unchanged draft of " + n.getName() + " must write nothing" );
            }
        }
        if ( !two_sequences ) {
            return note( file_name + " needs a tip carrying TWO sequences" );
        }
        if ( !properties ) {
            return note( file_name + " needs properties" );
        }
        if ( !distribution ) {
            return note( file_name + " needs a distribution with a point" );
        }
        if ( !dated_event ) {
            return note( file_name + " needs a dated internal node with an event" );
        }
        return true;
    }

    private static boolean rootingDemosOk() {
        final Phylogeny locked = load( "not-rerootable.xml" );
        if ( ( locked == null ) || locked.isRerootable() || ( Rerooting.refusal( locked ) != Rerooting.NOT_REROOTABLE ) ) {
            return note( "not-rerootable.xml must be marked rerootable=\"false\"" );
        }
        // the pair for events on branches: refused with its own reason (nothing in the file says so), the twin not
        final Phylogeny events = load( "branch-events.xml" );
        final Phylogeny events_none = load( "branch-events-none.xml" );
        if ( ( events == null ) || !events.isRerootable() || ( Rerooting.refusal( events ) != Rerooting.BRANCH_EVENTS ) ) {
            return note( "branch-events.xml must be refused for its branch events, its own flag left re-rootable" );
        }
        if ( ( events_none == null ) || Rerooting.hasBranchEvents( events_none ) || ( Rerooting.refusal( events_none ) != null )
                || !events.toNewHampshire().equals( events_none.toNewHampshire() ) ) {
            return note( "branch-events-none.xml must be the same tree without branch events, and re-rootable" );
        }
        int stated = 0;
        for( final org.forester.phylogeny.iterators.PhylogenyNodeIterator it = events.iteratorPreorder(); it.hasNext(); ) {
            final org.forester.phylogeny.data.PropertiesList pl = it.next().getNodeData().getProperties();
            stated += pl == null ? 0 : pl.getProperties( Rerooting.BRANCH_EVENT_REF ).size();
        }
        if ( stated != 6 ) {
            return note( "branch-events.xml should state 6 events on its branches, states " + stated );
        }
        // ...and the pair for the "Branch Events" display: offered (and on) for the one, not for the twin; four
        // branches state the six events, so four texts are drawn
        if ( !AptxUtil.scanForDataPresence( events ).contains( DisplayOption.SHOW_BRANCH_EVENTS )
                || AptxUtil.scanForDataPresence( events_none ).contains( DisplayOption.SHOW_BRANCH_EVENTS )
                || ( BranchEventText.nodesWithEvents( events ).size() != 4 ) ) {
            return note( "branch-events.xml must offer the Branch Events display for its 4 branches with events, its twin not" );
        }
        final Phylogeny unrooted = load( "unrooted-node-data.xml" );
        if ( ( unrooted == null ) || !unrooted.isDeclaredUnrooted() || ( Rerooting.refusal( unrooted ) != null )
                || ( Rerooting.internalNodesWithData( unrooted ) < 3 ) ) {
            return note( "unrooted-node-data.xml must be declared unrooted, re-rootable, with data on >= 3 internal nodes" );
        }
        // ... and midpoint-rooting it changes the clade of at least one annotated node, so the warning is demonstrable
        final Phylogeny rooted = unrooted.copy();
        org.forester.phylogeny.PhylogenyMethods.midpointRoot( rooted );
        if ( Rerooting.dataNodesWhoseCladeChanges( unrooted, rooted ) < 1 ) {
            return note( "midpoint-rooting unrooted-node-data.xml must change the clade of an annotated node" );
        }
        return true;
    }

    private static boolean hasAtLeastTips( final String file_name, final int min_tips ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        if ( phy.getNumberOfExternalNodes() < min_tips ) {
            return note( file_name + " must have at least " + min_tips + " tips (for meaningful zebra row bands)" );
        }
        return true;
    }

    /** The tree has a genuine outlier branch: at least one branch exceeds the auto break cap
     *  ({@code LONG_BRANCH_BREAK_MULTIPLIER} * median positive branch length). Delegates to the PRODUCTION helpers so
     *  the demo guard tracks the shipping threshold. */
    private static boolean hasOutlierBranch( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        final double cap = TreePanelUtil.longBranchBreakCap( phy, TreePanel.LONG_BRANCH_BREAK_MULTIPLIER );
        if ( cap <= 0 ) {
            return note( file_name + " must have positive branch lengths (a break cap)" );
        }
        for( final java.util.Iterator<PhylogenyNode> it = phy.iteratorPreorder(); it.hasNext(); ) {
            if ( it.next().getDistanceToParent() > cap ) {
                return true;
            }
        }
        return note( file_name + " must carry an outlier branch longer than the auto break cap " + cap );
    }

    private static boolean hasInternalDateInterval( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        for( final java.util.Iterator<PhylogenyNode> it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( !n.isExternal() && n.getNodeData().isHasDate() && ( n.getNodeData().getDate().getMin() != null )
                    && ( n.getNodeData().getDate().getMax() != null ) ) {
                return true;
            }
        }
        return note( file_name + " must carry an INTERNAL-node <date> with a min/max interval (for HPD age bars)" );
    }

    /** At least one EXTERNAL tip carries a {@code <date>} with a min/max interval (a fossil FAD/LAD range) -- what the
     *  Fossil Range Bars overlay draws. Delegates to the PRODUCTION predicate that drives the auto-enable, so the demo
     *  guard and the shipping code can't drift. */
    private static boolean hasExternalDateInterval( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        if ( AptxUtil.isHasFossilRanges( phy ) ) {
            return true;
        }
        return note( file_name + " must carry an EXTERNAL-tip <date> with a min/max interval on a non-calendar tree (for fossil range bars)" );
    }

    /** Every external tip's {@code <date>} value is at least {@code min_ma} Ma -- i.e. the tree is FOSSIL-ONLY (no extant
     *  tip at/near the present), the case the fossil-only geologic alignment targets. */
    /** The demo's age window really does fall inside one or two Series, so the geologic axis bands Epoch over Stage
     *  (the file exists to show that). Reads the tree's own dates, exactly as {@code timeAxisRootAgeMa} does. */
    private static boolean spansOneOrTwoSeries( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        double oldest = 0, youngest = Double.MAX_VALUE;
        for ( final java.util.Iterator<PhylogenyNode> it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( n.getNodeData().isHasDate() && ( n.getNodeData().getDate().getValue() != null ) ) {
                final double v = n.getNodeData().getDate().getValue().doubleValue();
                oldest = Math.max( oldest, v );
                if ( n.isExternal() ) {
                    youngest = Math.min( youngest, v );
                }
            }
        }
        final GeologicTimeScale.Rank[] ranks = GeologicTimeScale.bandRanks( youngest, oldest );
        if ( ( ranks[ 0 ] != GeologicTimeScale.Rank.EPOCH ) || ( ranks[ 1 ] != GeologicTimeScale.Rank.AGE ) ) {
            System.out.println( "  [DemoTreesTest] " + file_name + " (" + youngest + "-" + oldest
                    + " Ma) must span one or two Series so the axis bands Epoch over Stage, got " + ranks[ 0 ] + "/"
                    + ranks[ 1 ] );
            return false;
        }
        return true;
    }

    private static boolean allExternalDatesAtLeast( final String file_name, final double min_ma ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        for( final java.util.Iterator<PhylogenyNode> it = phy.iteratorExternalForward(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( !n.getNodeData().isHasDate() || ( n.getNodeData().getDate().getValue() == null )
                    || ( n.getNodeData().getDate().getValue().doubleValue() < min_ma ) ) {
                return note( file_name + " must be fossil-only: every tip's <date> value >= " + min_ma + " Ma" );
            }
        }
        return true;
    }

    /** The oldest node {@code <date>} value is at least {@code min_ma} Ma (so the geologic axis picks the deep-time
     *  band pair -- e.g. Eon/Era for an Archean tree). */
    private static boolean oldestDateAtLeast( final String file_name, final double min_ma ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        double oldest = 0;
        for( final java.util.Iterator<PhylogenyNode> it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( n.getNodeData().isHasDate() && ( n.getNodeData().getDate().getValue() != null ) ) {
                oldest = Math.max( oldest, n.getNodeData().getDate().getValue().doubleValue() );
            }
        }
        if ( oldest < min_ma ) {
            return note( file_name + " oldest <date> must be >= " + min_ma + " Ma (deep time), was " + oldest );
        }
        return true;
    }

    /** At least {@code min_tips} external tips carry a sequence with a domain architecture of &ge;1 domain. */
    private static boolean hasDomainArchitectures( final String file_name, final int min_tips ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        int n = 0;
        for( final PhylogenyNode tip : phy.getExternalNodes() ) {
            if ( tip.getNodeData().isHasSequence()
                    && ( tip.getNodeData().getSequence().getDomainArchitecture() != null )
                    && ( tip.getNodeData().getSequence().getDomainArchitecture().getDomains().size() > 0 ) ) {
                ++n;
            }
        }
        if ( n < min_tips ) {
            return note( file_name + " must carry domain architectures on >= " + min_tips + " tips, found " + n );
        }
        // The domain rollover offers two different links, and the README says so, so the demo has to show
        // BOTH: a domain with a Pfam accession opens its entry, one with only a name can be looked up. If
        // every domain gained an accession -- or lost one -- half of what the gallery entry promises would
        // silently stop being demonstrated while this check stayed green.
        int with_acc = 0;
        int without_acc = 0;
        for( final PhylogenyNode tip : phy.getExternalNodes() ) {
            if ( !tip.getNodeData().isHasSequence()
                    || ( tip.getNodeData().getSequence().getDomainArchitecture() == null ) ) {
                continue;
            }
            final org.forester.phylogeny.data.DomainArchitecture da = tip.getNodeData().getSequence()
                    .getDomainArchitecture();
            for( int k = 0; k < da.getNumberOfDomains(); ++k ) {
                if ( NodeHoverText.pfamAccession( da.getDomain( k ) ) != null ) {
                    ++with_acc;
                }
                else {
                    ++without_acc;
                }
            }
        }
        if ( with_acc < 1 ) {
            return note( file_name + " must carry at least one real Pfam accession, so the rollover's "
                    + "entry link is demonstrated; found none" );
        }
        if ( without_acc < 1 ) {
            return note( file_name + " must leave at least one domain WITHOUT an accession, so the "
                    + "look-it-up-by-name route is demonstrated too; all " + with_acc + " have one" );
        }
        return true;
    }

    /**
     * The animal backbone exists to demo THREE ranks annotated at once, so the thing to guard is that all three are
     * really there and really nest: every tip taxonomised, and phylum / class / order all present on the internal
     * clades (offline, no lookup). Without any one of them the demo silently degrades to fewer columns than the
     * gallery entry promises.
     */
    private static boolean animalTreeOk( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        if ( phy.getNumberOfExternalNodes() < 20 ) {
            return note( file_name + " must span at least 20 animals, has " + phy.getNumberOfExternalNodes() );
        }
        for( final PhylogenyNode ext : phy.getExternalNodes() ) {
            if ( !ext.getNodeData().isHasTaxonomy()
                    || ForesterUtil.isEmpty( ext.getNodeData().getTaxonomy().getScientificName() ) ) {
                return note( file_name + ": every tip needs a scientific name (missing on " + ext.getName() + ")" );
            }
        }
        for( final String rank : new String[] { "phylum", "class", "order" } ) {
            if ( !hasRank( file_name, rank ) ) {
                return false; // hasRank reports which rank is missing
            }
        }
        // sponges AND mammals: the span the demo is named for
        return hasClade( file_name, "Porifera" ) && hasClade( file_name, "Mammalia" ) && hasClade( file_name,
                                                                                                  "Chordata" );
    }

    /** Whether some node carries {@code clade} as its scientific name (an internal clade annotation). */
    private static boolean hasClade( final String file_name, final String clade ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        for( final PhylogenyNode n : phy.getNodesViaScientificName( clade ) ) {
            if ( n != null ) {
                return true;
            }
        }
        return note( file_name + " must contain the clade '" + clade + "'" );
    }

    /** The bat phylogeny: &ge;30 species; every TIP carries a taxonomy with a scientific name, a common name AND a
     *  synonym; and the INTERNAL nodes carry rank annotations at 'family' and 'genus' (so Colorize / Annotate Clades by
     *  Rank works offline). Guards the taxonomy richness the demo advertises. */
    private static boolean batTreeOk( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        if ( phy.getNumberOfExternalNodes() < 30 ) {
            return note( file_name + " must have at least 30 species, has " + phy.getNumberOfExternalNodes() );
        }
        for( final PhylogenyNode ext : phy.getExternalNodes() ) {
            if ( !ext.getNodeData().isHasTaxonomy() ) {
                return note( file_name + ": every tip must carry a taxonomy (missing on " + ext.getName() + ")" );
            }
            final org.forester.phylogeny.data.Taxonomy t = ext.getNodeData().getTaxonomy();
            if ( ForesterUtil.isEmpty( t.getScientificName() ) || ForesterUtil.isEmpty( t.getCommonName() )
                    || t.getSynonyms().isEmpty() ) {
                return note( file_name + ": every tip must have a scientific name, common name AND a synonym (tip '"
                        + ext.getName() + "')" );
            }
        }
        return hasRank( file_name, "family" ) && hasRank( file_name, "genus" ); // clade annotations for rank colorize
    }

    /** The lagomorph time tree: &ge;15 species, a dated time tree with branch lengths, and internal clade annotations at
     *  'family' and 'genus' (so the geologic axis + offline rank colorize both work). */
    private static boolean lagomorphTreeOk( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        if ( phy.getNumberOfExternalNodes() < 15 ) {
            return note( file_name + " must have at least 15 species, has " + phy.getNumberOfExternalNodes() );
        }
        for( final PhylogenyNode ext : phy.getExternalNodes() ) {
            final org.forester.phylogeny.data.Taxonomy t = ext.getNodeData().isHasTaxonomy()
                    ? ext.getNodeData().getTaxonomy() : null;
            if ( ( t == null ) || ForesterUtil.isEmpty( t.getScientificName() )
                    || ForesterUtil.isEmpty( t.getCommonName() ) ) {
                return note( file_name + ": every tip must carry a scientific + common name (tip '" + ext.getName()
                        + "')" );
            }
        }
        return hasRank( file_name, "family" ) && hasRank( file_name, "genus" ); // clade annotations for rank colorize
    }

    private static boolean hasBranchLengths( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        if ( !( org.forester.phylogeny.PhylogenyMethods.calculateMaxDistanceToRoot( phy ) > 0.0 ) ) {
            return note( file_name + " must carry branch lengths (a positive max distance to root) for a scale axis" );
        }
        return true;
    }

    /** The companion CSV parses and its key column joins onto every tip of the tree (no unmatched rows, no tip left out). */
    private static boolean csvJoinMatchesAllTips( final String tree_file, final String csv_file ) {
        final Phylogeny phy = load( tree_file );
        if ( phy == null ) {
            return false;
        }
        final File csv = new File( DEMO_DIR + csv_file );
        if ( !csv.exists() ) {
            return note( csv_file + " is missing from the demo gallery (" + csv.getAbsolutePath() + ")" );
        }
        try {
            final NodeDataImporter.Table table = NodeDataImporter.parseTable( java.nio.file.Files.readString( csv.toPath() ) );
            final NodeDataImporter.MatchReport rep = NodeDataImporter.dryRun( phy, table, table.defaultKeyColumn(),
                    NodeDataImporter.MatchBy.TIP_NAME );
            if ( ( rep.getTipsWithoutRow() != 0 ) || ( rep.getRowsUnmatched() != 0 ) ) {
                return note( csv_file + " should join onto every tip of " + tree_file + " (tips without a row: "
                        + rep.getTipsWithoutRow() + ", unmatched rows: " + rep.getRowsUnmatched() + ")" );
            }
            if ( !rep.getPropertyColumns().contains( "host" ) || !rep.getPropertyColumns().contains( "reads" ) ) {
                return note( csv_file + " should import the host + reads columns: " + rep.getPropertyColumns() );
            }
            return true;
        }
        catch ( final Exception e ) {
            return note( csv_file + " could not be read/joined: " + e.getMessage() );
        }
    }

    /**
     * The pangenome presence/absence demo keeps every promise its README row makes. Each is asserted here so none can
     * quietly become false -- the generator's first draft promised a draft genome "missing most of its genes" that
     * its seed had left only 35% blank, and nothing would have said so:
     * <ol>
     * <li>the tree is PLAIN (100 tips, no node carries a property), so the import is what adds the data;</li>
     * <li>the table's key column is the one the import dialog preselects, and it joins onto every tip, 40 genes;</li>
     * <li>every cell is an ordinal 0..4 or blank, all five values occur, and a blank stays UNFILLED after the join;</li>
     * <li>exactly one strain is a draft genome with at least half of its genes unassessed;</li>
     * <li>the core genes (the table's first 8 columns) are mostly 4, so the core band is actually visible;</li>
     * <li>View &gt; Order Matrix Columns &gt; Same as Table lays the 40 columns out in the TABLE's order -- and that
     * order differs from the candidate ranking, so the demo shows the difference rather than coinciding with it;</li>
     * <li>the default, Clustered, keeps the 8 core genes together as one block.</li>
     * </ol>
     */
    private static boolean pangenomeDemoOk( final String tree_file, final String tsv_file ) {
        final Phylogeny phy = load( tree_file );
        if ( phy == null ) {
            return false;
        }
        if ( phy.getNumberOfExternalNodes() != 100 ) {
            return note( tree_file + " should have 100 strains, got " + phy.getNumberOfExternalNodes() );
        }
        for( final PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( ( n.getNodeData().getProperties() != null ) && ( n.getNodeData().getProperties().size() > 0 ) ) {
                return note( tree_file + " must be a PLAIN tree -- node " + n.getName() + " carries properties, so the"
                        + " import would not be what adds the data" );
            }
        }
        final File tsv = new File( DEMO_DIR + tsv_file );
        if ( !tsv.exists() ) {
            return note( tsv_file + " is missing from the demo gallery (" + tsv.getAbsolutePath() + ")" );
        }
        try {
            final java.util.List<String> lines = java.nio.file.Files.readAllLines( tsv.toPath() );
            final String[] header = lines.get( 0 ).split( "\t", -1 );
            if ( header.length != 41 ) {
                return note( tsv_file + " should have a key column + 40 genes, got " + header.length + " columns" );
            }
            int blanks = 0;
            int drafts = 0;
            final boolean[] seen = new boolean[ 5 ];
            final int[] core_fours = new int[ 8 ];
            final int[] core_assessed = new int[ 8 ];
            for( int r = 1; r < lines.size(); ++r ) {
                final String[] cells = lines.get( r ).split( "\t", -1 );
                if ( cells.length != header.length ) {
                    return note( tsv_file + " row " + r + " has " + cells.length + " cells, not " + header.length );
                }
                int row_blanks = 0;
                for( int c = 1; c < cells.length; ++c ) {
                    if ( cells[ c ].isEmpty() ) {
                        ++row_blanks;
                        continue;
                    }
                    final int v;
                    try {
                        v = Integer.parseInt( cells[ c ] );
                    }
                    catch ( final NumberFormatException e ) {
                        return note( tsv_file + " row " + r + ": \"" + cells[ c ] + "\" is not an ordinal 0..4" );
                    }
                    if ( ( v < 0 ) || ( v > 4 ) ) {
                        return note( tsv_file + " row " + r + ": " + v + " is outside the ordinal scale 0..4" );
                    }
                    seen[ v ] = true;
                    if ( c <= 8 ) {
                        ++core_assessed[ c - 1 ];
                        if ( v == 4 ) {
                            ++core_fours[ c - 1 ];
                        }
                    }
                }
                blanks += row_blanks;
                if ( ( row_blanks * 2 ) >= 40 ) {
                    ++drafts;
                }
            }
            for( int v = 0; v <= 4; ++v ) {
                if ( !seen[ v ] ) {
                    return note( tsv_file + " never uses certainty " + v + " -- the demo must span the whole scale" );
                }
            }
            if ( drafts != 1 ) {
                return note( tsv_file + " should have exactly ONE draft genome with at least half its genes"
                        + " unassessed, got " + drafts );
            }
            for( int c = 0; c < 8; ++c ) {
                if ( ( core_fours[ c ] * 2 ) <= core_assessed[ c ] ) {
                    return note( "core gene " + header[ c + 1 ] + " should be mostly 4 (the visible core band), got "
                            + core_fours[ c ] + " of " + core_assessed[ c ] );
                }
            }
            // the import, as the dialog would run it
            final NodeDataImporter.Table table = NodeDataImporter.parseTable( String.join( "\n", lines ) + "\n" );
            final int key = table.defaultKeyColumn();
            if ( ( key != 0 ) || !"strain".equals( table.getHeaders()[ key ] ) ) {
                return note( tsv_file + ": the import dialog should preselect \"strain\" as the key, got column " + key );
            }
            final NodeDataImporter.ImportResult res = NodeDataImporter.apply( phy, table, key,
                                                                               NodeDataImporter.MatchBy.TIP_NAME );
            if ( ( res.getTipsAnnotated() != 100 ) || ( res.getRowsMatched() != 100 )
                    || ( res.getPropertyColumns().size() != 40 ) ) {
                return note( tsv_file + " should join onto all 100 strains with 40 genes, got " + res.getTipsAnnotated()
                        + " tips, " + res.getRowsMatched() + " rows, " + res.getPropertyColumns().size() + " columns" );
            }
            int props = 0;
            for( final PhylogenyNode tip : phy.getExternalNodes() ) {
                props += tip.getNodeData().getProperties().size();
            }
            if ( props != ( 4000 - blanks ) ) {
                return note( "a blank cell must stay UNFILLED, not become a 0: expected " + ( 4000 - blanks )
                        + " properties after the join, got " + props );
            }
            // View > Clustergram: the table's own column order, which is NOT the candidate ranking
            final java.util.List<String> table_order = new java.util.ArrayList<String>();
            for( int c = 1; c < header.length; ++c ) {
                table_order.add( "meta:" + header[ c ] );
            }
            final java.util.List<String> matrix = new java.util.ArrayList<String>();
            for( final AnnotationColumns.ColumnSpec s : MainFrame.clustergramColumnSpecs( phy ) ) {
                if ( s._type == AnnotationColumns.Type.MATRIX ) {
                    matrix.add( s._ref );
                }
            }
            if ( !matrix.equals( table_order ) ) {
                return note( "the Clustergram's table-order building block (Order Matrix Columns > Same as Table) should"
                        + " follow the table's column order; got " + matrix );
            }
            // the default, Clustered: the 8 core genes (the table's first 8 columns) must come out as ONE block
            final java.util.List<String> clustered = MatrixColumnOrder.order( table_order,
                                                                              MatrixColumnOrder.Mode.CLUSTERED, phy );
            final java.util.List<Integer> core_at = new java.util.ArrayList<Integer>();
            for( int c = 0; c < 8; ++c ) {
                core_at.add( clustered.indexOf( table_order.get( c ) ) );
            }
            java.util.Collections.sort( core_at );
            if ( ( core_at.get( 7 ) - core_at.get( 0 ) ) != 7 ) {
                return note( "clustered, the 8 core genes should form one contiguous block, found at " + core_at );
            }
            if ( PropertyColorScheme.colorableRefs( phy ).equals( table_order ) ) {
                return note( "the candidate ranking equals the table order, so this demo cannot show the difference" );
            }
            return true;
        }
        catch ( final Exception e ) {
            return note( tsv_file + " could not be read/joined: " + e );
        }
    }

    private static final String[] SPARSE_CAPSULE  = { "cps_K1", "cps_K2", "cps_K5", "cps_K20", "cps_K54", "cps_K64" };
    private static final String[] SPARSE_PROPHAGE = { "prophage_Mu", "prophage_P2", "prophage_lambda",
            "prophage_HK97", "prophage_Sf6", "prophage_T1" };
    private static final String[] SPARSE_RARE     = { "prophage_Mu", "prophage_P2", "prophage_lambda",
            "prophage_HK97", "prophage_Sf6", "prophage_T1", "orf_hypo_1", "orf_hypo_2" };

    /**
     * The sparse accessory genome demo keeps the promises its README row makes -- the ones the pangenome demo cannot,
     * because every pair of ITS 40 genes co-occurs somewhere:
     * <ol>
     * <li>the tree is PLAIN (50 tips, no node carries a property), so the import is what adds the data;</li>
     * <li>the table joins onto every tip, 18 genes, every cell an ordinal 0..4 or blank, and a blank stays UNFILLED;</li>
     * <li>the eight rare columns really are rare and really are disjoint: no two of them are present together in any
     * strain, so this matrix HAS the double zeros the two clustered modes disagree about;</li>
     * <li>Clustered (Euclidean) puts all eight of them side by side as one contiguous block -- the artefact -- and
     * makes each prophage's NEAREST column another rare gene it shares no strain with;</li>
     * <li>Clustered (ignoring shared absence) breaks that block up and makes each prophage's nearest column the
     * capsule locus of its own lineage -- all six of them.</li>
     * </ol>
     * Points 4 and 5 are the same assertion asked of the two distances and answered the other way, so neither mode
     * can quietly become the other.
     */
    private static boolean sparseAccessoryDemoOk( final String tree_file, final String tsv_file ) {
        final Phylogeny phy = load( tree_file );
        if ( phy == null ) {
            return false;
        }
        if ( phy.getNumberOfExternalNodes() != 50 ) {
            return note( tree_file + " should have 50 strains, got " + phy.getNumberOfExternalNodes() );
        }
        for( final PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( ( n.getNodeData().getProperties() != null ) && ( n.getNodeData().getProperties().size() > 0 ) ) {
                return note( tree_file + " must be a PLAIN tree -- node " + n.getName() + " carries properties" );
            }
        }
        final File tsv = new File( DEMO_DIR + tsv_file );
        if ( !tsv.exists() ) {
            return note( tsv_file + " is missing from the demo gallery (" + tsv.getAbsolutePath() + ")" );
        }
        try {
            final java.util.List<String> lines = java.nio.file.Files.readAllLines( tsv.toPath() );
            final String[] header = lines.get( 0 ).split( "\t", -1 );
            if ( header.length != 19 ) {
                return note( tsv_file + " should have a key column + 18 genes, got " + header.length + " columns" );
            }
            int blanks = 0;
            for( int r = 1; r < lines.size(); ++r ) {
                final String[] cells = lines.get( r ).split( "\t", -1 );
                if ( cells.length != header.length ) {
                    return note( tsv_file + " row " + r + " has " + cells.length + " cells, not " + header.length );
                }
                for( int c = 1; c < cells.length; ++c ) {
                    if ( cells[ c ].isEmpty() ) {
                        ++blanks;
                        continue;
                    }
                    final int v;
                    try {
                        v = Integer.parseInt( cells[ c ] );
                    }
                    catch ( final NumberFormatException e ) {
                        return note( tsv_file + " row " + r + ": \"" + cells[ c ] + "\" is not an ordinal 0..4" );
                    }
                    if ( ( v < 0 ) || ( v > 4 ) ) {
                        return note( tsv_file + " row " + r + ": " + v + " is outside the ordinal scale 0..4" );
                    }
                }
            }
            if ( blanks < 1 ) {
                return note( tsv_file + " should have unassessed cells -- a blank is not a 0" );
            }
            final NodeDataImporter.Table table = NodeDataImporter.parseTable( String.join( "\n", lines ) + "\n" );
            final int key = table.defaultKeyColumn();
            if ( ( key != 0 ) || !"strain".equals( table.getHeaders()[ key ] ) ) {
                return note( tsv_file + ": the import dialog should preselect \"strain\" as the key, got column " + key );
            }
            final NodeDataImporter.ImportResult res = NodeDataImporter.apply( phy, table, key,
                                                                               NodeDataImporter.MatchBy.TIP_NAME );
            if ( ( res.getTipsAnnotated() != 50 ) || ( res.getPropertyColumns().size() != 18 ) ) {
                return note( tsv_file + " should join onto all 50 strains with 18 genes, got " + res.getTipsAnnotated()
                        + " tips, " + res.getPropertyColumns().size() + " columns" );
            }
            int props = 0;
            for( final PhylogenyNode tip : phy.getExternalNodes() ) {
                props += tip.getNodeData().getProperties().size();
            }
            if ( props != ( ( 50 * 18 ) - blanks ) ) {
                return note( "a blank cell must stay UNFILLED, not become a 0: expected " + ( ( 50 * 18 ) - blanks )
                        + " properties after the join, got " + props );
            }
            final java.util.List<String> table_order = new java.util.ArrayList<String>();
            for( int c = 1; c < header.length; ++c ) {
                table_order.add( "meta:" + header[ c ] );
            }
            final Double[][] v = MatrixColumnOrder.values( table_order, phy );
            // the eight rare columns are present in no strain together -- what makes this matrix the right fixture
            for( int a = 0; a < SPARSE_RARE.length; ++a ) {
                for( int b = a + 1; b < SPARSE_RARE.length; ++b ) {
                    final int ia = table_order.indexOf( "meta:" + SPARSE_RARE[ a ] );
                    final int ib = table_order.indexOf( "meta:" + SPARSE_RARE[ b ] );
                    if ( ( ia < 0 ) || ( ib < 0 ) ) {
                        return note( tsv_file + " is missing a rare gene column" );
                    }
                    for( int t = 0; t < v[ ia ].length; ++t ) {
                        if ( ( v[ ia ][ t ] != null ) && ( v[ ib ][ t ] != null ) && ( v[ ia ][ t ] >= 3 )
                                && ( v[ ib ][ t ] >= 3 ) ) {
                            return note( SPARSE_RARE[ a ] + " and " + SPARSE_RARE[ b ] + " are both present in strain "
                                    + t + ", so this demo no longer isolates the double-zero problem" );
                        }
                    }
                }
            }
            final double[][] de = MatrixColumnOrder.distances( v );
            final double[][] db = MatrixColumnOrder.brayCurtisDistances( v );
            for( int c = 0; c < SPARSE_PROPHAGE.length; ++c ) {
                final int g = table_order.indexOf( "meta:" + SPARSE_PROPHAGE[ c ] );
                final String euclid = table_order.get( nearestColumn( de, g ) );
                final String bray = table_order.get( nearestColumn( db, g ) );
                if ( !isRare( euclid ) ) {
                    return note( "Euclidean should make " + SPARSE_PROPHAGE[ c ] + "'s nearest column another RARE gene"
                            + " (the double-zero artefact this demo shows), got " + euclid );
                }
                if ( !bray.equals( "meta:" + SPARSE_CAPSULE[ c ] ) ) {
                    return note( "Bray-Curtis should make " + SPARSE_PROPHAGE[ c ] + "'s nearest column its own lineage's "
                            + SPARSE_CAPSULE[ c ] + ", got " + bray );
                }
            }
            // and the whole orders: one contiguous rare block under Euclidean, broken up under Bray-Curtis
            if ( rareSpan( MatrixColumnOrder.order( table_order, MatrixColumnOrder.Mode.CLUSTERED, phy ) ) != 8 ) {
                return note( "clustered on Euclidean distance, the 8 rare genes should come out as ONE contiguous"
                        + " block" );
            }
            if ( rareSpan( MatrixColumnOrder.order( table_order, MatrixColumnOrder.Mode.CLUSTERED_PRESENCE,
                                                    phy ) ) == 8 ) {
                return note( "ignoring shared absence, the 8 rare genes must NOT stay one block -- that is the whole"
                        + " difference between the two modes" );
            }
            return true;
        }
        catch ( final Exception e ) {
            return note( tsv_file + " could not be read/joined: " + e );
        }
    }

    private static boolean isRare( final String ref ) {
        for( final String r : SPARSE_RARE ) {
            if ( ref.equals( "meta:" + r ) ) {
                return true;
            }
        }
        return false;
    }

    /** How many columns the 8 rare ones span in {@code order}: 8 when they are one contiguous block. */
    private static int rareSpan( final java.util.List<String> order ) {
        int lo = Integer.MAX_VALUE;
        int hi = -1;
        for( final String r : SPARSE_RARE ) {
            final int at = order.indexOf( "meta:" + r );
            lo = Math.min( lo, at );
            hi = Math.max( hi, at );
        }
        return ( hi - lo ) + 1;
    }

    private static int nearestColumn( final double[][] d, final int g ) {
        int best = -1;
        for( int k = 0; k < d.length; ++k ) {
            if ( ( k != g ) && ( ( best < 0 ) || ( d[ g ][ k ] < d[ g ][ best ] ) ) ) {
                best = k;
            }
        }
        return best;
    }

    /** The GTDB-Tk-style companion table parses, its classification column joins onto EVERY tip by name, and applying
     *  it (via {@link org.forester.archaeopteryx.tools.GtdbTaxonomy}) writes a gtdb:phylum property + a taxonomy onto
     *  the tips -- so the "Import GTDB Taxonomy" demo lights up offline. */
    private static boolean gtdbDemoOk( final String tree_file, final String tsv_file ) {
        final Phylogeny phy = load( tree_file );
        if ( phy == null ) {
            return false;
        }
        // the genome tree must start WITHOUT taxonomy (the whole point of importing it)
        if ( phy.getFirstExternalNode().getNodeData().isHasTaxonomy() ) {
            return note( tree_file + " tips should carry no taxonomy before the GTDB import" );
        }
        final File tsv = new File( DEMO_DIR + tsv_file );
        if ( !tsv.exists() ) {
            return note( tsv_file + " is missing from the demo gallery (" + tsv.getAbsolutePath() + ")" );
        }
        try {
            final NodeDataImporter.Table table = NodeDataImporter.parseTable( java.nio.file.Files.readString( tsv.toPath() ) );
            // find the GTDB classification column and pair it with the other (key) column
            int class_col = -1;
            for ( int c = 0; ( class_col < 0 ) && ( c < table.getColumnCount() ); ++c ) {
                for ( int r = 0; r < table.getRowCount(); ++r ) {
                    if ( org.forester.archaeopteryx.tools.GtdbTaxonomy.looksLikeGtdb( table.getCell( r, c ) ) ) {
                        class_col = c;
                        break;
                    }
                }
            }
            if ( class_col < 0 ) {
                return note( tsv_file + " has no GTDB classification column (a d__..;p__..;s__.. value)" );
            }
            final int key_col = ( class_col == 0 ) ? 1 : 0;
            final java.util.Map<String, String> map = new java.util.HashMap<String, String>();
            for ( int r = 0; r < table.getRowCount(); ++r ) {
                map.put( table.getCell( r, key_col ), table.getCell( r, class_col ) );
            }
            final int annotated = org.forester.archaeopteryx.tools.GtdbTaxonomy.applyByTipName( phy, map );
            if ( annotated != phy.getNumberOfExternalNodes() ) {
                return note( tsv_file + " should annotate all " + phy.getNumberOfExternalNodes() + " tips of " + tree_file
                        + ", annotated " + annotated );
            }
            // every tip must now carry a gtdb:phylum property + a taxonomy
            for ( final org.forester.phylogeny.iterators.PhylogenyNodeIterator it = phy.iteratorExternalForward(); it.hasNext(); ) {
                final org.forester.phylogeny.PhylogenyNode tip = it.next();
                if ( !tip.getNodeData().isHasTaxonomy() ) {
                    return note( tree_file + " tip " + tip.getName() + " has no taxonomy after the GTDB import" );
                }
                if ( propValue( tip, "gtdb:phylum" ) == null ) {
                    return note( tree_file + " tip " + tip.getName() + " has no gtdb:phylum property after the GTDB import" );
                }
            }
            return true;
        }
        catch ( final Exception e ) {
            return note( tsv_file + " could not be read/applied: " + e.getMessage() );
        }
    }

    private static String propValue( final org.forester.phylogeny.PhylogenyNode n, final String ref ) {
        if ( ( n.getNodeData() == null ) || ( n.getNodeData().getProperties() == null ) ) {
            return null;
        }
        for ( final org.forester.phylogeny.data.Property p : n.getNodeData().getProperties().getProperties() ) {
            if ( ref.equals( p.getRef() ) ) {
                return p.getValue();
            }
        }
        return null;
    }

    /** The Auspice/Nextstrain v2 JSON demo parses via {@link org.forester.io.parsers.json.AuspiceJsonParser}, is a
     *  dated calendar tree with &ge;5 tips, and carries a discrete 'region' trait with confidence (-> pies). */
    private static boolean auspiceDemoOk( final String file_name ) {
        final File file = new File( DEMO_DIR + file_name );
        if ( !file.exists() ) {
            return note( file_name + " is missing from the demo gallery (" + file.getAbsolutePath() + ")" );
        }
        try {
            final org.forester.io.parsers.json.AuspiceJsonParser parser = new org.forester.io.parsers.json.AuspiceJsonParser();
            parser.setSource( file );
            final Phylogeny[] phys = parser.parse();
            if ( ( phys == null ) || ( phys.length != 1 ) || phys[ 0 ].isEmpty() ) {
                return note( file_name + " did not yield one non-empty tree" );
            }
            final Phylogeny phy = phys[ 0 ];
            if ( phy.getNumberOfExternalNodes() < 15 ) {
                return note( file_name + " must have >= 15 tips, has " + phy.getNumberOfExternalNodes() );
            }
            if ( AptxUtil.detectTimeTree( phy ) != AptxUtil.TIME_TREE_KIND.DATED ) {
                return note( file_name + " must be detected as a dated time tree" );
            }
            if ( !TreePanelUtil.ancestralStateTraits( phy ).contains( "region" ) ) {
                return note( file_name + " must carry a 'region' ancestral-state trait (for pies)" );
            }
            // num_date is exposed as a numeric property so it can drive the "Color by" date gradient -- it must show
            // up in the colour-by refs AND be typed numeric (a gradient), which is what makes "Color by date" work
            if ( !hasTipProperty( phy, "nextstrain:num_date" )
                    || !PropertyColorScheme.colorableRefs( phy ).contains( "nextstrain:num_date" )
                    || !PropertyColorScheme.numericRefs( phy ).contains( "nextstrain:num_date" ) ) {
                return note( file_name + " must offer nextstrain:num_date as a NUMERIC 'Color by' ref (date gradient)" );
            }
            // host metadata with real variety (mostly human + at least one non-human -> a useful 'Color by host')
            final java.util.Set<String> hosts = tipPropertyValues( phy, "nextstrain:host" );
            if ( hosts.size() < 2 || !hosts.contains( "Homo sapiens" ) ) {
                return note( file_name + " must carry a 'host' trait with >= 2 distinct values incl. Homo sapiens, got "
                        + hosts );
            }
            return true;
        }
        catch ( final Exception e ) {
            return note( file_name + " could not be read: " + e.getMessage() );
        }
    }

    /** Parse a demo phyloXML file, asserting it is present, error-free and a single non-empty tree; null on any failure
     *  (with a message). Uses the XSD-VALIDATING parser when the schema is on the classpath ({@link #XSD_ON_CLASSPATH} --
     *  the Ant/CI path), so a schema-invalid demo (a mis-ordered/misplaced element, or app state written on a node
     *  instead of the phylogeny) fails the always-run suite instead of surfacing only as a silent runtime quirk; falls
     *  back to the lenient parser when the XSD isn't staged. */
    private static Phylogeny load( final String file_name ) {
        final File file = new File( DEMO_DIR + file_name );
        if ( !file.exists() ) {
            return fail( file_name + " is missing from the demo gallery (" + file.getAbsolutePath() + ")" );
        }
        try {
            final PhyloXmlParser parser = XSD_ON_CLASSPATH ? PhyloXmlParser.createPhyloXmlParserXsdValidating()
                                                           : PhyloXmlParser.createPhyloXmlParser();
            final Phylogeny[] phys = ParserBasedPhylogenyFactory.getInstance().create( file, parser );
            if ( parser.getErrorCount() > 0 ) {
                return fail( file_name + " parsed with errors: " + parser.getErrorMessages() );
            }
            if ( ( phys == null ) || ( phys.length != 1 ) || ( phys[ 0 ] == null ) || phys[ 0 ].isEmpty() ) {
                return fail( file_name + " did not yield exactly one non-empty tree" );
            }
            return phys[ 0 ];
        }
        catch ( final Exception e ) {
            return fail( file_name + " could not be read: " + e.getMessage() );
        }
    }

    private static boolean hasNumericRef( final String file_name, final String ref ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        if ( !PropertyColorScheme.numericRefs( phy ).contains( ref ) ) {
            return note( file_name + " must offer numeric property '" + ref + "' for its feature demo" );
        }
        return true;
    }

    /**
     * The "properties in labels" demo only makes its point if every tip really does carry SIX fields, one of them
     * ('data:accession') with a DIFFERENT value on every tip. That unique field is precisely what
     * {@code colorableRefs} drops and what the Annotation Fields chooser must still offer for the label, so a
     * regression that thinned the demo down -- or that made the field constant -- would leave the gallery green
     * while the demo no longer demonstrated anything.
     */
    private static boolean hasSixFieldsWithAUniqueOne( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        final java.util.List<String> refs = TreePanelUtil.userVisiblePropertyRefs( phy );
        if ( refs.size() < 6 ) {
            return note( file_name + " should offer at least 6 annotation fields, has " + refs.size() );
        }
        final java.util.Set<String> unique_values = new java.util.HashSet<String>();
        for( final PhylogenyNode leaf : phy.getExternalNodes() ) {
            final String acc = PropertyColorScheme.valueFor( leaf, "data:accession" );
            if ( acc == null ) {
                return note( file_name + " every tip needs a 'data:accession' value" );
            }
            unique_values.add( acc );
        }
        if ( unique_values.size() != phy.getExternalNodes().size() ) {
            return note( file_name + " 'data:accession' must differ on every tip (that is what makes it a "
                    + "label-only field), got " + unique_values.size() + " distinct values for "
                    + phy.getExternalNodes().size() + " tips" );
        }
        if ( PropertyColorScheme.colorableRefs( phy ).contains( "data:accession" ) ) {
            return note( file_name + " 'data:accession' should NOT be colorable -- the demo's point is that the "
                    + "chooser offers it for the LABEL anyway" );
        }
        return true;
    }

    /** The color-by demo must keep at least one tip WITHOUT a host, so the legend's "no value" row shows. */
    /** show-only-matches.xml: the tips each search its text names speaks for, and the 14 its README row counts from.
     *  What the window shows is ShowOnlyMatchesTest's. */
    private static boolean showOnlyMatchesOk( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        if ( phy.getNumberOfExternalNodes() != 14 ) {
            return note( file_name + ": 14 tips expected, got " + phy.getNumberOfExternalNodes() );
        }
        final String[][] want = {
                { "swine_2009", "A/Mexico/2009, A/swine/Iowa/2009, A/swine/Ohio/2009" },
                { "Asia", "A/Hanoi/2011, A/duck/Hunan/2011, A/isolate_17/2012, A/isolate_22/2013" },
                { "Europe", "A/Paris/2012, A/Rome/2014, A/goose/Berlin/2013, A/isolate_31/2014" },
                { "Swine", "A/Mexico/2009, A/swine/Iowa/2009, A/swine/Ohio/2009" }, // the clade's name has the word
                { "Avian", "A/duck/Hunan/2011, A/goose/Berlin/2013, A/teal/Cairo/2018" } };
        for( final String[] w : want ) {
            final java.util.Set<String> got = new java.util.TreeSet<String>();
            for( final PhylogenyNode tip : SearchTips.tips( phy, SearchTips.Query.of( SearchField.anyText(), SearchMode.CONTAINS,
                                                                                         w[ 0 ], null, false ) ) ) {
                got.add( tip.getName() );
            }
            if ( !String.join( ", ", got ).equals( w[ 1 ] ) ) {
                return note( file_name + ": a search for " + w[ 0 ] + " must speak for " + w[ 1 ] + ", got " + got );
            }
        }
        return true;
    }

    /** color-branches.xml: one named clade per case of the rule (one host; one host, nested; two hosts; one host and
     *  a tip without; two hosts under a node stating its own). What is drawn is ColorBranchesTest's. */
    private static boolean colorBranchesOk( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        final String[][] want = { { "humans", "[Human]", "0" }, { "birds", "[Avian]", "0" }, { "birds_inner", "[Avian]", "0" },
                { "mixed", "[Human, Swine]", "0" }, { "gap", "[Swine]", "1" }, { "inferred", "[Bat, Human]", "0" } };
        for( final String[] w : want ) {
            final PhylogenyNode clade;
            try {
                clade = phy.getNode( w[ 0 ] );
            }
            catch ( final Exception e ) {
                return note( file_name + ": no clade named " + w[ 0 ] );
            }
            final java.util.Set<String> hosts = new java.util.TreeSet<String>();
            int without = 0;
            for( final PhylogenyNode tip : clade.getAllExternalDescendants() ) {
                final String h = PropertyColorScheme.valueFor( tip, "data:host" );
                if ( h == null ) {
                    ++without;
                }
                else {
                    hosts.add( h );
                }
            }
            if ( !hosts.toString().equals( w[ 1 ] ) || ( without != Integer.parseInt( w[ 2 ] ) ) ) {
                return note( file_name + ": clade " + w[ 0 ] + " must hold hosts " + w[ 1 ] + " and " + w[ 2 ]
                        + " tip(s) without one, got " + hosts + " and " + without );
            }
            final String own = PropertyColorScheme.valueFor( clade, "data:host" );
            if ( "inferred".equals( w[ 0 ] ) ? !"Bat".equals( own ) : ( own != null ) ) {
                return note( file_name + ": only the node inferred states a host of its own (Bat); " + w[ 0 ] + " states " + own );
            }
        }
        return true;
    }

    private static boolean hasHostlessTip( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        for( final PhylogenyNode leaf : phy.getExternalNodes() ) {
            if ( PropertyColorScheme.valueFor( leaf, "data:host" ) == null ) {
                return true;
            }
        }
        return note( file_name + " must keep a host-less tip (demos the legend's 'no value' row)" );
    }

    private static boolean hasCategoricalRef( final String file_name, final String ref ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        boolean present = false;
        for( final PhylogenyNode leaf : phy.getExternalNodes() ) {
            if ( PropertyColorScheme.valueFor( leaf, ref ) != null ) {
                present = true;
                break;
            }
        }
        if ( !present ) {
            return note( file_name + " must carry property '" + ref + "' on at least one tip" );
        }
        // 'categorical' means it is NOT treated as a numeric gradient
        if ( PropertyColorScheme.numericRefs( phy ).contains( ref ) ) {
            return note( file_name + " property '" + ref + "' should be categorical, not numeric" );
        }
        return true;
    }

    /** True iff at least one species scientific name appears on more than one EXTERNAL tip (a paralog) -- the property
     *  the taxonomy reconciliation needs to be able to recover a gene duplication. */
    private static boolean hasParalogSpecies( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        final HashMap<String, Integer> counts = new HashMap<>();
        for( final PhylogenyNodeIterator it = phy.iteratorExternalForward(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( n.getNodeData().isHasTaxonomy() ) {
                final String sci = n.getNodeData().getTaxonomy().getScientificName();
                if ( ( sci != null ) && !sci.isEmpty() ) {
                    counts.merge( sci, 1, Integer::sum );
                }
            }
        }
        for( final Integer c : counts.values() ) {
            if ( c >= 2 ) {
                return true;
            }
        }
        return note( file_name + " must have at least one species on >1 tip (a paralog) for reconciliation" );
    }

    private static boolean hasRank( final String file_name, final String rank ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        for( final Iterator<PhylogenyNode> it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( n.getNodeData().isHasTaxonomy() && rank.equals( n.getNodeData().getTaxonomy().getRank() ) ) {
                return true;
            }
        }
        return note( file_name + " must carry an in-tree taxonomy at rank '" + rank + "' (offline colorize)" );
    }

    /** The BEAST NEXUS demo parses its [&...] annotations into structured data: internal-node HPD date intervals,
     *  posterior confidences, and a numeric beast:rate property on every node. */
    private static boolean beastAnnotationsOk( final String file_name ) {
        final Phylogeny phy = loadNexusBeast( file_name );
        if ( phy == null ) {
            return false;
        }
        int intervals = 0;
        int posteriors = 0;
        int rates = 0;
        for( final Iterator<PhylogenyNode> it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( !n.isExternal() && n.getNodeData().isHasDate() && ( n.getNodeData().getDate().getMin() != null )
                    && ( n.getNodeData().getDate().getMax() != null ) ) {
                intervals++;
            }
            if ( !n.isExternal() && n.getBranchData().isHasConfidences() ) {
                posteriors++;
            }
            if ( ( n.getNodeData().getProperties() != null )
                    && !n.getNodeData().getProperties().getProperties( "beast:rate" ).isEmpty() ) {
                rates++;
            }
        }
        if ( intervals < 3 ) {
            return note( file_name + " internal nodes must carry HPD date intervals (height_95%_HPD), got " + intervals );
        }
        if ( posteriors < 3 ) {
            return note( file_name + " internal nodes must carry posterior confidences, got " + posteriors );
        }
        if ( rates < 5 ) {
            return note( file_name + " nodes must carry a numeric beast:rate property, got " + rates );
        }
        // FigTree colours: "#" + Java's SIGNED Color.getRGB() int, on a tip and LEADING an internal node's blob
        int colours = 0;
        for( final Iterator<PhylogenyNode> it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( n.getBranchData().getBranchColor() != null ) {
                if ( n.getBranchData().getBranchColor().getValue().getRGB() != 0xFF801B39 ) {
                    return note( file_name + " !color=#-8381639 must decode to 0x801B39" );
                }
                if ( !n.isExternal() && !n.getBranchData().isHasConfidences() ) {
                    return note( file_name + " a !color-led blob must keep its posterior" );
                }
                colours++;
            }
        }
        if ( colours != 2 ) {
            return note( file_name + " must carry two FigTree branch colours, got " + colours );
        }
        return true;
    }

    /** The Time | Div pair. {@code rated} states a clock rate on all 8 branches and is offered the switch;
     *  {@code one_unrated} is the SAME tree -- names, lengths, dates, every other rate -- with isolate_C's rate taken
     *  out, and is not. Both date their 5 tips at height 0 and both have a time layout, so the refusal is for the
     *  rate and nothing else. The numbers the README row quotes (8, 7, 5) are asserted here. */
    private static boolean beastRatePairOk( final String rated, final String one_unrated ) {
        final Phylogeny full = loadAsOpened( rated );
        final Phylogeny part = loadAsOpened( one_unrated );
        if ( ( full == null ) || ( part == null ) ) {
            return false;
        }
        if ( ( full.getNodeCount() != 9 ) || ( part.getNodeCount() != 9 ) ) {
            return note( "the Time | Div pair must have 9 nodes (8 branches) each, got " + full.getNodeCount()
                    + " and " + part.getNodeCount() );
        }
        final Iterator<PhylogenyNode> fi = full.iteratorPreorder();
        final Iterator<PhylogenyNode> pi = part.iteratorPreorder();
        int full_rated = 0;
        int part_rated = 0;
        int zero_tips = 0;
        String unrated_name = null;
        while ( fi.hasNext() ) {
            final PhylogenyNode f = fi.next();
            final PhylogenyNode p = pi.next();
            if ( !f.getName().equals( p.getName() ) || ( f.getDistanceToParent() != p.getDistanceToParent() )
                    || ( f.getNumberOfDescendants() != p.getNumberOfDescendants() ) ) {
                return note( one_unrated + " must be the same tree as " + rated + " (differs at \"" + f.getName()
                        + "\")" );
            }
            final org.forester.phylogeny.data.Date fd = f.getNodeData().getDate();
            final org.forester.phylogeny.data.Date pd = p.getNodeData().getDate();
            if ( ( fd == null ) || ( pd == null ) || ( fd.getValue() == null ) || ( pd.getValue() == null )
                    || ( fd.getValue().compareTo( pd.getValue() ) != 0 ) ) {
                return note( "every node of the Time | Div pair must carry the same date (at \"" + f.getName() + "\")" );
            }
            if ( f.isExternal() && ( fd.getValue().signum() == 0 ) ) {
                ++zero_tips;
            }
            if ( f.isRoot() ) {
                continue;
            }
            final String fr = rateOf( f );
            final String pr = rateOf( p );
            if ( fr != null ) {
                ++full_rated;
            }
            if ( pr != null ) {
                ++part_rated;
                if ( !pr.equals( fr ) ) {
                    return note( "a rate " + one_unrated + " states must be the one " + rated + " states (at \""
                            + f.getName() + "\")" );
                }
            }
            else {
                unrated_name = p.getName();
            }
        }
        if ( zero_tips != 5 ) {
            return note( rated + " must date its 5 tips at height 0, got " + zero_tips );
        }
        if ( full_rated != 8 ) {
            return note( rated + " must state a rate on all 8 branches, got " + full_rated );
        }
        if ( ( part_rated != 7 ) || !"isolate_C".equals( unrated_name ) ) {
            return note( one_unrated + " must state a rate on 7 of 8 branches, all but isolate_C; got " + part_rated
                    + ", unrated: " + unrated_name );
        }
        if ( !BranchLengthLayout.isTimeDerivable( full ) || !BranchLengthLayout.isTimeDerivable( part ) ) {
            return note( "both halves of the Time | Div pair must have a time layout (tips dated 0 are dated)" );
        }
        if ( !BranchLengthLayout.isApplicable( full )
                || ( BranchLengthLayout.divergenceSource( full ) != BranchLengthLayout.DIVERGENCE_SOURCE.CLOCK_RATE ) ) {
            return note( rated + " must be offered Time | Div, its divergence derived from the clock rate" );
        }
        if ( BranchLengthLayout.isApplicable( part )
                || ( BranchLengthLayout.divergenceSource( part ) != BranchLengthLayout.DIVERGENCE_SOURCE.NONE ) ) {
            return note( one_unrated + " must NOT be offered Time | Div: one branch states no rate" );
        }
        return true;
    }

    private static String numberOf( final PhylogenyNode n, final String ref ) {
        if ( ( n.getNodeData().getProperties() == null ) || n.getNodeData().getProperties().getProperties( ref ).isEmpty() ) {
            return null;
        }
        return n.getNodeData().getProperties().getProperties( ref ).get( 0 ).getValue();
    }

    private static String dateOf( final PhylogenyNode n ) {
        return ( ( n.getNodeData().getDate() == null ) || ( n.getNodeData().getDate().getValue() == null ) ) ? null
                : n.getNodeData().getDate().getValue().toPlainString();
    }

    /**
     * A pair for the joint rule. {@code twin} is {@code original} with ONE datum taken out at {@code where} -- its
     * date ({@code date_out}) or its recorded divergence -- and is otherwise the same tree: names, lengths, every
     * other date, divergence and rate. The original is offered Time | Div, the twin is not, and for the reason
     * named: the layout that lost the datum cannot state every branch, the other still can. {@code nodes} is the
     * number the README row quotes: the original states the datum on all of them, the twin on all but one.
     */
    private static boolean twinWithOneDatumOutOk( final String original,
                                                  final String twin,
                                                  final String where,
                                                  final boolean date_out,
                                                  final int nodes ) {
        final Phylogeny full = loadAsOpened( original );
        final Phylogeny part = loadAsOpened( twin );
        if ( ( full == null ) || ( part == null ) ) {
            return false;
        }
        if ( ( full.getNodeCount() != nodes ) || ( part.getNodeCount() != nodes ) ) {
            return note( original + " and " + twin + " must have " + nodes + " nodes each, got " + full.getNodeCount()
                    + " and " + part.getNodeCount() );
        }
        final Iterator<PhylogenyNode> fi = full.iteratorPreorder();
        final Iterator<PhylogenyNode> pi = part.iteratorPreorder();
        int differences = 0;
        int stated_in_full = 0;
        int stated_in_part = 0;
        while ( fi.hasNext() ) {
            final PhylogenyNode f = fi.next();
            final PhylogenyNode p = pi.next();
            if ( ( date_out ? dateOf( f ) : numberOf( f, "nextstrain:div" ) ) != null ) {
                ++stated_in_full;
            }
            if ( ( date_out ? dateOf( p ) : numberOf( p, "nextstrain:div" ) ) != null ) {
                ++stated_in_part;
            }
            if ( !f.getName().equals( p.getName() ) || ( f.getDistanceToParent() != p.getDistanceToParent() ) ) {
                return note( twin + " must be the same tree as " + original + " (differs at \"" + f.getName() + "\")" );
            }
            final String[] of_full = { dateOf( f ), numberOf( f, "nextstrain:div" ), numberOf( f, "beast:rate" ) };
            final String[] of_part = { dateOf( p ), numberOf( p, "nextstrain:div" ), numberOf( p, "beast:rate" ) };
            for( int i = 0; i < 3; ++i ) {
                if ( ( of_full[ i ] == null ) ? ( of_part[ i ] != null ) : !of_full[ i ].equals( of_part[ i ] ) ) {
                    ++differences;
                    final boolean the_one = where.equals( f.getName() ) && ( i == ( date_out ? 0 : 1 ) )
                            && ( of_full[ i ] != null ) && ( of_part[ i ] == null );
                    if ( !the_one ) {
                        return note( twin + " may differ from " + original + " only by the "
                                + ( date_out ? "date" : "divergence" ) + " of \"" + where + "\"; it differs at \""
                                + f.getName() + "\": " + of_full[ i ] + " / " + of_part[ i ] );
                    }
                }
            }
        }
        if ( differences != 1 ) {
            return note( twin + " must differ from " + original + " by exactly one datum, got " + differences );
        }
        if ( ( stated_in_full != nodes ) || ( stated_in_part != ( nodes - 1 ) ) ) {
            return note( original + " must state the " + ( date_out ? "date" : "divergence" ) + " on all " + nodes
                    + " nodes and " + twin + " on " + ( nodes - 1 ) + "; got " + stated_in_full + " and "
                    + stated_in_part );
        }
        if ( !BranchLengthLayout.isApplicable( full ) ) {
            return note( original + " must be offered Time | Div, or its twin's refusal proves nothing" );
        }
        if ( BranchLengthLayout.isApplicable( part ) ) {
            return note( twin + " must NOT be offered Time | Div: a layout cannot state the branch of \"" + where + "\"" );
        }
        final boolean time_ok = BranchLengthLayout.isTimeDerivable( part );
        final boolean div_ok = BranchLengthLayout.divergenceSource( part ) != BranchLengthLayout.DIVERGENCE_SOURCE.NONE;
        if ( date_out ? ( time_ok || !div_ok ) : ( !time_ok || div_ok ) ) {
            return note( twin + " must be refused for its " + ( date_out ? "date" : "divergence" )
                    + " and nothing else; time layout " + time_ok + ", divergence layout " + div_ok );
        }
        return true;
    }

    /** A twin of {@code beast-annotations.nex} that is NOT offered Time | Div, for the reason its numbers name: of its
     *  {@code branches} branches {@code with_length} state a length and {@code with_rate} state a {@code beast:rate}
     *  property (as written, whatever it is worth); it has a time layout or not; its divergence source is
     *  {@code source}. The original is offered the switch, or the refusal proves nothing. */
    private static boolean notOfferedTwinOk( final String twin,
                                             final int branches,
                                             final int with_length,
                                             final int with_rate,
                                             final boolean time_layout,
                                             final BranchLengthLayout.DIVERGENCE_SOURCE source ) {
        final Phylogeny full = loadAsOpened( "beast-annotations.nex" );
        final Phylogeny part = loadAsOpened( twin );
        if ( ( full == null ) || ( part == null ) ) {
            return false;
        }
        if ( !BranchLengthLayout.isApplicable( full ) ) {
            return note( "beast-annotations.nex must be offered Time | Div, or the refusal of " + twin + " proves nothing" );
        }
        int n_branches = 0;
        int n_length = 0;
        int n_rate = 0;
        for( final Iterator<PhylogenyNode> it = part.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( n.isRoot() ) {
                continue;
            }
            ++n_branches;
            if ( n.getDistanceToParent() != org.forester.phylogeny.data.PhylogenyDataUtil.BRANCH_LENGTH_DEFAULT ) {
                ++n_length;
            }
            if ( rateOf( n ) != null ) {
                ++n_rate;
            }
        }
        if ( ( n_branches != branches ) || ( n_length != with_length ) || ( n_rate != with_rate ) ) {
            return note( twin + " must have " + branches + " branches, " + with_length + " with a length and " + with_rate
                    + " with a rate; got " + n_branches + ", " + n_length + ", " + n_rate );
        }
        if ( BranchLengthLayout.isApplicable( part ) ) {
            return note( twin + " must NOT be offered Time | Div" );
        }
        if ( ( BranchLengthLayout.isTimeDerivable( part ) != time_layout )
                || ( BranchLengthLayout.divergenceSource( part ) != source ) ) {
            return note( twin + " must be refused for the reason it names: time layout " + time_layout + ", source "
                    + source + "; got " + BranchLengthLayout.isTimeDerivable( part ) + ", "
                    + BranchLengthLayout.divergenceSource( part ) );
        }
        return true;
    }

    /** The div of A/Dakar/8/2016 is WRITTEN {@code 0.0189d}: the Nexus reader keeps it as the text it is
     *  ({@code beast:div}), never as a recorded divergence, and the tree is refused for that alone -- its twin,
     *  differing by that one letter, is offered Time | Div. (A phyloXML {@code nextstrain:div} spelled so reaches
     *  {@link BranchLengthLayout} as text, which refuses it itself: BranchLengthLayoutTest.) */
    private static boolean divSpellingOk( final String original, final String twin ) {
        final Phylogeny full = loadAsOpened( original );
        final Phylogeny part = loadAsOpened( twin );
        if ( ( full == null ) || ( part == null ) ) {
            return false;
        }
        final PropertiesList props = part.getNode( "A/Dakar/8/2016" ).getNodeData().getProperties();
        final String as_text = ( props == null ) || props.getProperties( "beast:div" ).isEmpty() ? null
                : props.getProperties( "beast:div" ).get( 0 ).getValue();
        if ( !"0.0189d".equals( as_text )
                || ( ( props != null ) && !props.getProperties( BranchLengthLayout.DIV_PROPERTY_REF ).isEmpty() ) ) {
            return note( twin + ": A/Dakar/8/2016's div must be kept as the text 0.0189d, not as a recorded divergence;"
                    + " got " + as_text );
        }
        if ( !BranchLengthLayout.isApplicable( full ) || ( BranchLengthLayout.divergenceSource( full )
                != BranchLengthLayout.DIVERGENCE_SOURCE.STORED ) ) {
            return note( original + " must be offered Time | Div from its recorded divergence" );
        }
        if ( BranchLengthLayout.isApplicable( part ) || !BranchLengthLayout.isTimeDerivable( part )
                || ( BranchLengthLayout.divergenceSource( part ) != BranchLengthLayout.DIVERGENCE_SOURCE.NONE ) ) {
            return note( twin + " must be refused for its spelling alone: time layout yes, no divergence source" );
        }
        return true;
    }

    /** The rate of isolate_C is WRITTEN {@code 0.0026d} in the file, and read as written. */
    private static boolean rateSpellingOk( final String file_name ) {
        final Phylogeny phy = loadAsOpened( file_name );
        return ( phy != null ) && ( "0.0026d".equals( rateOf( phy.getNode( "isolate_C" ) ) )
                || note( file_name + ": isolate_C's rate must read 0.0026d, got " + rateOf( phy.getNode( "isolate_C" ) ) ) );
    }

    /** Every one of the 8 branches states a rate, and every rate is 0. */
    private static boolean ratesZeroOk( final String file_name ) {
        final Phylogeny phy = loadAsOpened( file_name );
        if ( phy == null ) {
            return false;
        }
        for( final Iterator<PhylogenyNode> it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( !n.isRoot() && ( ( rateOf( n ) == null ) || ( Double.parseDouble( rateOf( n ) ) != 0 ) ) ) {
                return note( file_name + ": every branch must state a rate of 0; " + n.getName() + " states " + rateOf( n ) );
            }
        }
        return true;
    }

    /** {@code beast-lengths-not-heights.nex}: isolate_A is stated 1.407 long between two nodes dated 1.2 apart.
     *  Offered the switch; divergence is 0.0031 x 1.407; and Time gives 1.407 back, the tree that was opened. */
    private static boolean lengthsNotHeightsOk( final String file_name ) {
        final Phylogeny phy = loadAsOpened( file_name );
        if ( phy == null ) {
            return false;
        }
        final PhylogenyNode a = phy.getNode( "isolate_A" );
        final double gap = a.getParent().getNodeData().getDate().getValue().doubleValue()
                - a.getNodeData().getDate().getValue().doubleValue();
        if ( ( a.getDistanceToParent() != 1.407 ) || ( Math.abs( gap - 1.2 ) > 1e-12 ) ) {
            return note( file_name + ": isolate_A must state 1.407 between nodes dated 1.2 apart; got "
                    + a.getDistanceToParent() + " and " + gap );
        }
        if ( !BranchLengthLayout.isApplicable( phy ) || BranchLengthLayout.arrivesShowingDivergence( phy ) ) {
            return note( file_name + " must be offered Time | Div and arrive showing time" );
        }
        final BranchLengthLayout.TimeLengths kept = BranchLengthLayout.TimeLengths.onScreen( phy );
        BranchLengthLayout.applyDivergence( phy, kept );
        if ( Math.abs( a.getDistanceToParent() - ( 0.0031 * 1.407 ) ) > 1e-15 ) {
            return note( file_name + ": divergence must be 0.0031 x 1.407, got " + a.getDistanceToParent() );
        }
        BranchLengthLayout.applyTime( phy, kept );
        if ( a.getDistanceToParent() != 1.407 ) {
            return note( file_name + ": Time must give back 1.407, got " + a.getDistanceToParent() );
        }
        return true;
    }

    /** {@code beast-negative-span.nex}: 9 nodes, every one dated and every branch rated, so it is offered the switch;
     *  exactly ONE of its 8 branches runs backwards, the (D,E) node's, stated at -0.05. Time keeps it, divergence
     *  states 0, and with the sign kept the lengths from the root to each of the 5 tips add up to 2.1, the gap
     *  between the root's date and the tip's. */
    private static boolean negativeSpanOk( final String file_name ) {
        final Phylogeny phy = loadAsOpened( file_name );
        if ( phy == null ) {
            return false;
        }
        if ( ( phy.getNodeCount() != 9 ) || !BranchLengthLayout.isApplicable( phy ) ) {
            return note( file_name + " must have 9 nodes and be offered Time | Div" );
        }
        final PhylogenyNode de = phy.getNode( "isolate_D" ).getParent();
        int negative = 0;
        for( final Iterator<PhylogenyNode> it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( !n.isRoot() && ( n.getDistanceToParent() < 0 ) ) {
                ++negative;
            }
        }
        if ( ( negative != 1 ) || ( de.getDistanceToParent() != -0.05 ) ) {
            return note( file_name + " must state exactly one negative length, -0.05 on the (D,E) node; got " + negative
                    + ", (D,E)=" + de.getDistanceToParent() );
        }
        final BranchLengthLayout.TimeLengths kept = BranchLengthLayout.TimeLengths.onScreen( phy );
        BranchLengthLayout.applyDivergence( phy, kept );
        if ( Double.doubleToRawLongBits( de.getDistanceToParent() ) != 0L ) {
            return note( file_name + ": divergence must state 0 for the negative length, got " + de.getDistanceToParent() );
        }
        BranchLengthLayout.applyTime( phy, kept );
        if ( de.getDistanceToParent() != -0.05 ) {
            return note( file_name + ": time must give back -0.05 as the file states it; got " + de.getDistanceToParent() );
        }
        int tips = 0;
        for( final PhylogenyNode tip : phy.getExternalNodes() ) {
            ++tips;
            double signed = 0; // NOT calculateDistanceToRoot(): it leaves negative lengths out of the sum
            for( PhylogenyNode n = tip; !n.isRoot(); n = n.getParent() ) {
                signed += n.getDistanceToParent();
            }
            if ( Math.abs( signed - 2.1 ) > 1e-12 ) {
                return note( file_name + ": the lengths from the root to " + tip.getName() + " must add up to 2.1; got "
                        + signed );
            }
        }
        if ( tips != 5 ) {
            return note( file_name + " must have 5 tips, got " + tips );
        }
        return true;
    }

    /** The node's {@code beast:rate} as written, or null when it states none. */
    private static String rateOf( final PhylogenyNode n ) {
        if ( ( n.getNodeData().getProperties() == null )
                || n.getNodeData().getProperties().getProperties( "beast:rate" ).isEmpty() ) {
            return null;
        }
        return n.getNodeData().getProperties().getProperties( "beast:rate" ).get( 0 ).getValue();
    }

    /** A demo file read exactly as File > Open (and aptx_render) reads it: parser by name / first line, the shared
     *  reading options, the internal-label policy. */
    private static Phylogeny loadAsOpened( final String file_name ) {
        final File file = new File( DEMO_DIR + file_name );
        if ( !file.exists() ) {
            return fail( file_name + " is missing from the demo gallery (" + file.getAbsolutePath() + ")" );
        }
        try {
            final Phylogeny[] phys = FigureRenderer.readTrees( file );
            if ( ( phys.length != 1 ) || ( phys[ 0 ] == null ) || phys[ 0 ].isEmpty() ) {
                return fail( file_name + " did not yield exactly one non-empty tree" );
            }
            return phys[ 0 ];
        }
        catch ( final Exception e ) {
            return fail( file_name + " could not be read: " + e.getMessage() );
        }
    }

    private static String propertyValue( final PhylogenyNode n, final String ref ) {
        if ( ( n.getNodeData().getProperties() == null ) || n.getNodeData().getProperties().getProperties( ref ).isEmpty() ) {
            return null;
        }
        return n.getNodeData().getProperties().getProperties( ref ).get( 0 ).getValue();
    }

    /** The clock-plot pair, read as File > Open reads it: 20 tips on 17 dates (four identical samples share one date
     *  and one divergence), every node dated and recording its divergence, in time -- and its twin, every tip on
     *  2024.0, offered Time | Div and refused the plot. The numbers the README quotes are pinned in ClockPlotTest. */
    private static boolean clockPlotPairOk( final String file_name, final String twin_name ) {
        final Phylogeny phy = loadAsOpened( file_name );
        final Phylogeny twin = loadAsOpened( twin_name );
        if ( ( phy == null ) || ( twin == null ) ) {
            return false;
        }
        final java.util.Set<String> dates = new java.util.HashSet<String>();
        int identical = 0;
        for( final Iterator<PhylogenyNode> it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( !n.getNodeData().isHasDate() || ( propertyValue( n, BranchLengthLayout.DIV_PROPERTY_REF ) == null ) ) {
                note( file_name + ": every node is dated and records its divergence; " + n.getName() + " does not" );
                return false;
            }
            if ( n.isExternal() ) {
                dates.add( n.getNodeData().getDate().getValue().toPlainString() );
                if ( n.getName().matches( "Americas/(7|8|9|10)/2023" )
                        && "2023.25".equals( n.getNodeData().getDate().getValue().toPlainString() )
                        && "0.0128".equals( propertyValue( n, BranchLengthLayout.DIV_PROPERTY_REF ) ) ) {
                    ++identical;
                }
            }
        }
        if ( ( phy.getNumberOfExternalNodes() != 20 ) || ( dates.size() != 17 ) || ( identical != 4 ) ) {
            note( file_name + ": 20 tips on 17 dates, four identical samples; got " + phy.getNumberOfExternalNodes() + ", "
                    + dates.size() + ", " + identical );
            return false;
        }
        final BranchLengthLayout.TimeLengths time = BranchLengthLayout.TimeLengths.onScreen( phy );
        if ( BranchLengthLayout.arrivesShowingDivergence( phy ) || !ClockPlot.isOffered( phy, time ) ) {
            note( file_name + ": arrives in time and has a clock plot" );
            return false;
        }
        for( final Iterator<PhylogenyNode> it = twin.iteratorExternalForward(); it.hasNext(); ) {
            if ( !"2024".equals( it.next().getNodeData().getDate().getValue().stripTrailingZeros().toPlainString() ) ) {
                note( twin_name + ": every tip sampled on 2024.0" );
                return false;
            }
        }
        final BranchLengthLayout.TimeLengths twin_time = BranchLengthLayout.TimeLengths.onScreen( twin );
        if ( !BranchLengthLayout.isApplicable( twin, twin_time ) || ClockPlot.isOffered( twin, twin_time ) ) {
            note( twin_name + ": offered Time | Div, refused the clock plot" );
            return false;
        }
        return true;
    }

    /** The best-clock-root pair, read as File > Open reads it: both have the root-to-tip clock plot over 16 tips and
     *  are rooted on S-4's branch; the demo's line falls (rate -0.00178, R2 0.06) and Best Clock Root has a place for
     *  the root where it rises (on the branch above the clade of Q, rate 0.00396, R2 0.976) -- the numbers the README
     *  row quotes; the twin's line falls too (rate -0.00446) and the search finds no root at which it rises. */
    private static boolean bestClockRootPairOk( final String file_name, final String twin_name ) {
        final Phylogeny phy = loadAsOpened( file_name );
        final Phylogeny twin = loadAsOpened( twin_name );
        if ( ( phy == null ) || ( twin == null ) ) {
            return false;
        }
        for( final Phylogeny p : new Phylogeny[] { phy, twin } ) {
            final PhylogenyNode s4 = p.getNode( "S-4" );
            if ( ( p.getNumberOfExternalNodes() != 16 ) || ( s4.getParent() != p.getRoot() ) || ( p.getRoot().getNumberOfDescendants() != 2 )
                    || ( ClockPlot.kind( p, BranchLengthLayout.TimeLengths.onScreen( p ) ) != ClockPlot.Kind.ROOT_TO_TIP )
                    || ( Rerooting.refusal( p ) != null ) ) {
                note( p.getName() + ": 16 dated tips, rooted on S-4's branch, the root-to-tip clock plot, re-rootable" );
                return false;
            }
        }
        final ClockRoot.Result best = ClockRoot.search( phy, BranchLengthLayout.TimeLengths.onScreen( phy ) );
        if ( !best.ok() || best._already_best || ( Math.abs( best._current._rate + 0.00178 ) > 0.000005 )
                || ( Math.abs( best._current._r2 - 0.06 ) > 0.005 ) || ( Math.abs( best._line._rate - 0.00396 ) > 0.000005 )
                || ( Math.abs( best._line._r2 - 0.976 ) > 0.0005 ) || !"Q".equals( best._node.getName() )
                || ( best._node.getNumberOfExternalNodes() != 4 ) ) {
            note( file_name + ": from rate -0.00178 (R2 0.06) to 0.00396 (R2 0.976), on the branch above Q; got "
                    + ( best.ok() ? best._current._rate + " " + best._current._r2 + " -> " + best._line._rate + " " + best._line._r2 + " above "
                            + best._node.getName() : best._reason.toString() ) );
            return false;
        }
        final ClockRoot.Result none = ClockRoot.search( twin, BranchLengthLayout.TimeLengths.onScreen( twin ) );
        if ( none.ok() || ( none._reason != ClockRoot.Reason.RATE ) || ( Math.abs( none._current._rate + 0.00446 ) > 0.000005 ) ) {
            note( twin_name + ": no root at which divergence grows with time (its own rate -0.00446); got "
                    + ( none.ok() ? "a root, rate " + none._line._rate : none._reason + " " + none._current._rate ) );
            return false;
        }
        return true;
    }

    /** The root-to-tip pair, read as File > Open reads it: a divergence tree (substitutions/site) of 16 tips, every
     *  tip dated (unit "year") and no ancestor, every branch with a length, NOT offered Time | Div and not a time tree
     *  (it may be re-rooted), offered the root-to-tip clock plot -- and its twin, S-3 undated by the file and by its
     *  name, refused the plot. The numbers the README quotes are pinned in ClockPlotTest. */
    private static boolean rootToTipPairOk( final String file_name, final String twin_name ) {
        final Phylogeny phy = loadAsOpened( file_name );
        final Phylogeny twin = loadAsOpened( twin_name );
        if ( ( phy == null ) || ( twin == null ) ) {
            return false;
        }
        int tips = 0;
        for( final Iterator<PhylogenyNode> it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( n.isExternal() ) {
                ++tips;
                if ( !n.getNodeData().isHasDate() || !"year".equals( n.getNodeData().getDate().getUnit() ) ) {
                    note( file_name + ": every tip is dated in years; " + n.getName() + " is not" );
                    return false;
                }
            }
            else if ( n.getNodeData().isHasDate() ) {
                note( file_name + ": no ancestor is dated; " + n.getName() + " is" );
                return false;
            }
            if ( !n.isRoot() && ( n.getDistanceToParent() == org.forester.phylogeny.data.PhylogenyDataUtil.BRANCH_LENGTH_DEFAULT ) ) {
                note( file_name + ": every branch states a length; " + n.getName() + "'s does not" );
                return false;
            }
        }
        if ( ( tips != 16 ) || !"substitutions/site".equals( phy.getDistanceUnit() ) ) {
            note( file_name + ": 16 tips in substitutions/site; got " + tips + ", " + phy.getDistanceUnit() );
            return false;
        }
        final BranchLengthLayout.TimeLengths time = BranchLengthLayout.TimeLengths.onScreen( phy );
        if ( BranchLengthLayout.isApplicable( phy, time ) || AptxUtil.isTimeTree( phy ) ) {
            note( file_name + ": no Time | Div, and not a time tree" );
            return false;
        }
        // and so NO time axis and no "Time tree" badge (Christian, 2026-10-24): the tips' sampling dates mean calendar
        // years, but the lengths are substitutions, and a calendar ruler over them read years off substitutions until
        // 0.11.190. The twin, 15 of 16 tips dated, the same
        for( final Phylogeny p : new Phylogeny[] { phy, twin } ) {
            if ( ( AptxUtil.deriveTimeAxisType( p ) != Options.TIME_AXIS_TYPE.NONE )
                    || ( AptxUtil.detectTimeTree( p ) == AptxUtil.TIME_TREE_KIND.DATED )
                    || ( AptxUtil.dateUnitAxisType( p ) != Options.TIME_AXIS_TYPE.CALENDAR ) ) {
                note( p.getName() + ": tip dates alone -- no time axis, no Time tree badge, and the dates still mean years; got "
                        + AptxUtil.deriveTimeAxisType( p ) + " / " + AptxUtil.detectTimeTree( p ) + " / "
                        + AptxUtil.dateUnitAxisType( p ) );
                return false;
            }
        }
        if ( ClockPlot.kind( phy, time ) != ClockPlot.Kind.ROOT_TO_TIP ) {
            note( file_name + ": the root-to-tip clock plot, got " + ClockPlot.kind( phy, time ) );
            return false;
        }
        final PhylogenyNode s3 = twin.getNode( "S-3" );
        if ( s3.getNodeData().isHasDate() || ( ClockPlot.rootToTipDate( s3 ) != null ) ) {
            note( twin_name + ": S-3 is dated neither by the file nor by its name" );
            return false;
        }
        if ( ClockPlot.isRootToTipTree( twin ) || ( ClockPlot.kind( twin, BranchLengthLayout.TimeLengths.onScreen( twin ) ) != null ) ) {
            note( twin_name + ": one tip undated, the plot is refused" );
            return false;
        }
        return true;
    }

    /** Auspice's "download Nexus" of a time tree opens like the same build's JSON: every node dated in calendar
     *  years (so: Calendar axis, a time tree), intervals on INTERNAL nodes only, nextstrain:div for Time | Div, and
     *  the unquoted values whole -- spaces, and the apostrophe that used to break the file. */
    private static boolean nextstrainNexusOk( final String file_name ) {
        final Phylogeny phy = loadAsOpened( file_name );
        if ( phy == null ) {
            return false;
        }
        int nodes = 0;
        int dated = 0;
        int div = 0;
        int tip_intervals = 0;
        int genuine_tip_intervals = 0;
        int internal_intervals = 0;
        for( final Iterator<PhylogenyNode> it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            nodes++;
            final org.forester.phylogeny.data.Date d = n.getNodeData().getDate();
            if ( ( d != null ) && ( d.getValue() != null ) && "year".equals( d.getUnit() ) ) {
                dated++;
                if ( ( d.getMin() != null ) && ( d.getMax() != null ) ) {
                    if ( n.isExternal() ) {
                        tip_intervals++;
                        genuine_tip_intervals += AptxUtil.isGenuineDateInterval( n ) ? 1 : 0;
                    }
                    else {
                        internal_intervals++;
                    }
                }
            }
            if ( propertyValue( n, "nextstrain:div" ) != null ) {
                div++;
            }
        }
        if ( ( phy.getNumberOfExternalNodes() != 6 ) || ( dated != nodes ) || ( div != nodes ) ) {
            return note( file_name + " every node must be dated in years and carry nextstrain:div, got " + dated + " / " + div
                    + " of " + nodes );
        }
        if ( ( tip_intervals != 6 ) || ( genuine_tip_intervals != 2 ) || ( internal_intervals != 5 ) ) {
            return note( file_name + " every interval is kept: 5 internal, 6 on tips of which 2 genuine (dated only to the year), got "
                    + internal_intervals + " / " + tip_intervals + " / " + genuine_tip_intervals );
        }
        // ...and they are SAMPLING-date uncertainty, for the Node Age Bars -- never fossil ranges
        if ( AptxUtil.isHasFossilRanges( phy ) || !AptxUtil.isHasSampledTipWithDateUncertainty( phy ) ) {
            return note( file_name + " a calendar tree's tip intervals must not read as fossil ranges" );
        }
        if ( ( AptxUtil.deriveTimeAxisType( phy ) != Options.TIME_AXIS_TYPE.CALENDAR ) || !AptxUtil.isTimeTree( phy ) ) {
            return note( file_name + " must open as a time tree with the Calendar axis" );
        }
        if ( !"C\u00f4te d'Ivoire".equals( propertyValue( phy.getNode( "A/Abidjan/3/2015" ), "beast:country" ) )
                || !"Democratic Republic of the Congo".equals( propertyValue( phy.getNode( "A/Kinshasa/2/2015" ), "beast:country" ) )
                || !"West Africa".equals( propertyValue( phy.getNode( "NODE_0000002" ), "beast:region" ) ) ) {
            return note( file_name + " unquoted values must survive whole: spaces, and an apostrophe" );
        }
        return true;
    }

    /** TreeTime writes the SAME date= on timetree.nexus and on divergence_tree.nexus. Only the tree whose branch
     *  lengths ARE those date differences becomes a time tree; both are TreeTime's (treetime:mutations). */
    private static boolean treeTimePairOk( final String time_file, final String divergence_file ) {
        final Phylogeny time = loadAsOpened( time_file );
        final Phylogeny div = loadAsOpened( divergence_file );
        if ( ( time == null ) || ( div == null ) ) {
            return false;
        }
        final java.util.SortedMap<String, String> time_descs = new java.util.TreeMap<String, String>();
        final java.util.SortedMap<String, String> div_descs = new java.util.TreeMap<String, String>();
        for( final Iterator<PhylogenyNode> it = time.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            final org.forester.phylogeny.data.Date d = n.getNodeData().getDate();
            if ( ( d == null ) || ( d.getValue() == null ) || !"year".equals( d.getUnit() )
                    || ( d.getValue().doubleValue() != Double.parseDouble( d.getDesc() ) ) ) {
                return note( time_file + " every date= must be promoted to a value in years (desc kept), node " + n.getName() );
            }
            time_descs.put( n.getName(), d.getDesc() );
        }
        for( final Iterator<PhylogenyNode> it = div.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            final org.forester.phylogeny.data.Date d = n.getNodeData().getDate();
            if ( ( d == null ) || ( d.getValue() != null ) || ForesterUtil.isEmpty( d.getDesc() ) ) {
                return note( divergence_file + " the same dates must stay descriptions on a divergence tree, node " + n.getName() );
            }
            div_descs.put( n.getName(), d.getDesc() );
        }
        if ( ( time_descs.size() != 11 ) || !time_descs.equals( div_descs ) ) {
            return note( "the TreeTime pair must carry IDENTICAL date= values on identical nodes -- that is its point" );
        }
        if ( ( AptxUtil.deriveTimeAxisType( time ) != Options.TIME_AXIS_TYPE.CALENDAR ) || !AptxUtil.isTimeTree( time ) ) {
            return note( time_file + " must open as a time tree with the Calendar axis" );
        }
        if ( ( AptxUtil.deriveTimeAxisType( div ) != Options.TIME_AXIS_TYPE.NONE ) || AptxUtil.isTimeTree( div ) ) {
            return note( divergence_file + " must NOT open as a time tree" );
        }
        for( final Phylogeny p : new Phylogeny[] { time, div } ) {
            if ( !"C404T,A871G,T902C".equals( propertyValue( p.getNode( "A/Dakar/8/2016" ), "treetime:mutations" ) ) ) {
                return note( "a TreeTime tree's mutations must survive whole, as treetime:mutations" );
            }
            // ... and each is an event on its branch, as the file writes it: nothing is added (the file does not say
            // whether a change is a nucleotide or an amino-acid one), and such a tree is not re-rooted
            final java.util.List<String> events = new java.util.ArrayList<>();
            for( final org.forester.phylogeny.data.Property pr : p.getNode( "A/Dakar/8/2016" ).getNodeData().getProperties()
                    .getProperties() ) {
                if ( "aptx:branch_event".equals( pr.getRef() ) ) {
                    events.add( pr.getValue() );
                }
            }
            if ( !events.equals( java.util.Arrays.asList( "C404T", "A871G", "T902C" ) ) || !Rerooting.hasBranchEvents( p ) ) {
                return note( "a TreeTime tree's mutations are branch events as written, and the tree is not re-rooted: " + events );
            }
        }
        return true;
    }

    /** TreeTime's Newick glues a node's name to its confidence; opened, they are apart again. */
    private static boolean treeTimeNewickOk( final String file_name ) {
        final Phylogeny phy = loadAsOpened( file_name );
        if ( phy == null ) {
            return false;
        }
        final double[] expected = { 0.98, 1.0, 0.81 };
        final String[] names = { "NODE_0000001", "NODE_0000002", "NODE_0000004" };
        for( int i = 0; i < names.length; ++i ) {
            final java.util.List<PhylogenyNode> found = phy.getNodes( names[ i ] );
            if ( ( found.size() != 1 ) || !found.get( 0 ).getBranchData().isHasConfidences()
                    || ( found.get( 0 ).getBranchData().getConfidence( 0 ).getValue() != expected[ i ] ) ) {
                return note( file_name + " " + names[ i ] + " must be restored, with confidence " + expected[ i ] );
            }
        }
        if ( ( phy.getNodes( "NODE_0000003" ).size() != 1 ) || phy.getNodes( "NODE_0000003" ).get( 0 ).getBranchData().isHasConfidences()
                || !"NODE_0000000".equals( phy.getRoot().getName() ) ) {
            return note( file_name + " a node without a confidence keeps its clean name and gets none" );
        }
        return true;
    }

    /** MrBayes' consensus: tips named through TRANSLATE, prob (+ its standard deviation) as the posterior
     *  probability, the file's LITERAL length (it stands between the node's two blobs), the rest as data, [&U]. */
    private static boolean mrBayesConsensusOk( final String file_name ) {
        final Phylogeny phy = loadAsOpened( file_name );
        if ( phy == null ) {
            return false;
        }
        if ( ( phy.getNumberOfExternalNodes() != 5 ) || ( phy.getNodes( "Homo_sapiens" ).size() != 1 ) ) {
            return note( file_name + " five tips, named through the TRANSLATE table" );
        }
        if ( phy.isRooted() || !phy.isDeclaredUnrooted() ) {
            return note( file_name + " [&U] declares the tree unrooted" );
        }
        final PhylogenyNode homo = phy.getNode( "Homo_sapiens" );
        final PhylogenyNode hp = homo.getParent();
        if ( Math.abs( homo.getDistanceToParent() - 0.0064 ) > 1e-12 ) {
            return note( file_name + " the literal length between the two blobs is the branch length, got "
                    + homo.getDistanceToParent() );
        }
        if ( ( hp.getBranchData().getNumberOfConfidences() != 1 ) || ( hp.getBranchData().getConfidence( 0 ).getValue() != 0.87 )
                || ( hp.getBranchData().getConfidence( 0 ).getStandardDeviation() != 0.021 )
                || !"posterior probability".equals( hp.getBranchData().getConfidence( 0 ).getType() ) ) {
            return note( file_name + " prob + prob_stddev must be ONE posterior-probability confidence (0.87, sd 0.021)" );
        }
        for( final String ref : new String[] { "beast:prob_range", "beast:prob_percent", "beast:prob_sd", "beast:length_mean",
                "beast:length_median", "beast:length_95_HPD" } ) {
            if ( propertyValue( hp, ref ) == null ) {
                return note( file_name + " must keep " + ref + " as data" );
            }
        }
        if ( hp.getNodeData().getDate() != null ) {
            return note( file_name + " length_95%HPD is a branch-length interval, never a date" );
        }
        return true;
    }

    /** A pair that differs only in what its branch lengths MEAN: the time tree is dated from its tip labels and opens
     *  on the Calendar axis, its divergence twin -- same topology, same labels, lengths in substitutions per site --
     *  keeps no dates at all and stays re-rootable. */
    private static boolean newickTimeTreePairOk( final String time_file, final String divergence_file ) {
        final Phylogeny time = loadAsOpened( time_file );
        final Phylogeny div = loadAsOpened( divergence_file );
        if ( ( time == null ) || ( div == null ) ) {
            return false;
        }
        if ( ( time.getNumberOfExternalNodes() != 8 ) || ( div.getNumberOfExternalNodes() != 8 ) ) {
            return note( "both halves of the Newick pair have eight tips" );
        }
        if ( ( AptxUtil.deriveTimeAxisType( time ) != Options.TIME_AXIS_TYPE.CALENDAR ) || !AptxUtil.isTimeTree( time ) ) {
            return note( time_file + " must open as a time tree on the Calendar axis" );
        }
        if ( ( time.getDescription() == null )
                || !time.getDescription().contains( "the branch lengths are years, and the root is at 2018.8452" ) ) {
            return note( time_file + " provenance sentence, got: " + time.getDescription() );
        }
        for( final PhylogenyNode tip : time.getExternalNodes() ) {
            final TipDateExtractor.DateMatch m = TipDateExtractor.parse( tip.getName(),
                                                                        TipDateExtractor.DayMonthOrder.DAY_FIRST );
            final org.forester.phylogeny.data.Date d = tip.getNodeData().getDate();
            if ( ( d == null ) || !"year".equals( d.getUnit() ) || ( d.getValue().doubleValue() < m.rangeStart() )
                    || ( d.getValue().doubleValue() > m.rangeEnd() ) ) {
                return note( time_file + " " + tip.getName() + " must be dated inside its labelled day, got " + d );
            }
        }
        for( final Iterator<PhylogenyNode> it = div.iteratorPreorder(); it.hasNext(); ) {
            if ( it.next().getNodeData().getDate() != null ) {
                return note( divergence_file + " substitutions per site must not be read as time" );
            }
        }
        if ( ( AptxUtil.deriveTimeAxisType( div ) != Options.TIME_AXIS_TYPE.NONE ) || AptxUtil.isTimeTree( div ) ) {
            return note( divergence_file + " must stay a plain distance tree (and stay re-rootable)" );
        }
        return true;
    }

    /** Opened as File &gt; Open opens it, a TreeAnnotator tree's unit-less heights become calendar dates, because its
     *  tip labels carry the sampling dates: the Calendar axis, a day-dated tip inside its day, the month-dated tip's
     *  sampled date a sampling uncertainty within March 2010, an HPD turned around, and the provenance sentence. */
    private static boolean beastTipDatesOk( final String file_name ) {
        final Phylogeny phy = loadAsOpened( file_name );
        if ( phy == null ) {
            return false;
        }
        if ( ( phy.getNumberOfExternalNodes() != 10 ) || ( phy.getNodes( "A/Brisbane/10/2010|2010-03" ).size() != 1 ) ) {
            return note( file_name + " ten tips, named through the Translate table" );
        }
        if ( ( AptxUtil.deriveTimeAxisType( phy ) != Options.TIME_AXIS_TYPE.CALENDAR ) || !AptxUtil.isTimeTree( phy ) ) {
            return note( file_name + " must open as a time tree on the Calendar axis" );
        }
        // the youngest tip, 26 Feb 2014, is day 57: its middle is 2014 + 56.5/365
        if ( ( phy.getDescription() == null )
                || !phy.getDescription().contains( "the sampling dates in 10 of 10 tip labels put height 0 at 2014.15479" ) ) {
            return note( file_name + " provenance sentence, got: " + phy.getDescription() );
        }
        for( final PhylogenyNode tip : phy.getExternalNodes() ) {
            final TipDateExtractor.DateMatch m = TipDateExtractor.parse( tip.getName(),
                                                                         TipDateExtractor.DayMonthOrder.DAY_FIRST );
            final org.forester.phylogeny.data.Date d = tip.getNodeData().getDate();
            if ( ( d == null ) || !"year".equals( d.getUnit() ) || ( d.getValue().doubleValue() < m.rangeStart() )
                    || ( d.getValue().doubleValue() > m.rangeEnd() ) ) {
                return note( file_name + " " + tip.getName() + " must read inside its labelled date, got " + d );
            }
        }
        // BEAST counts a day from its start, a label date is read at its middle: allow that day at either end
        final org.forester.phylogeny.data.Date march = phy.getNode( "A/Brisbane/10/2010|2010-03" ).getNodeData().getDate();
        if ( ( march.getMin() == null ) || ( march.getMin().compareTo( march.getMax() ) >= 0 )
                || ( march.getMin().doubleValue() < ( 2010 + ( 58.0 / 365 ) ) )
                || ( march.getMax().doubleValue() > ( 2010 + ( 91.0 / 365 ) ) ) ) {
            return note( file_name + " the month-dated tip's sampled date must span part of March 2010" );
        }
        if ( !AptxUtil.isHasSampledTipWithDateUncertainty( phy ) || AptxUtil.isHasFossilRanges( phy ) ) {
            return note( file_name + " on calendar time a tip's interval is a sampling uncertainty, never a fossil range" );
        }
        final org.forester.phylogeny.data.Date root = phy.getRoot().getNodeData().getDate();
        if ( ( Math.abs( root.getValue().doubleValue() - 2008.3 ) > 0.002 ) || ( root.getMin().doubleValue() >= 2008.3 )
                || ( root.getMax().doubleValue() <= 2008.3 ) ) {
            return note( file_name + " the root dates to 2008.3 with its HPD around it, got " + root.getValue() + " ["
                    + root.getMin() + ", " + root.getMax() + "]" );
        }
        if ( phy.getNode( "A/Perth/16/2009|2009-07-04" ).getParent().getBranchData().getNumberOfConfidences() != 1 ) {
            return note( file_name + " the posterior support is kept" );
        }
        return true;
    }

    /** Load a NEXUS demo file with BEAST-style annotation parsing on (the phyloXML {@link #load} helper is XML-only). */
    private static Phylogeny loadNexusBeast( final String file_name ) {
        final File file = new File( DEMO_DIR + file_name );
        if ( !file.exists() ) {
            return fail( file_name + " is missing from the demo gallery (" + file.getAbsolutePath() + ")" );
        }
        try {
            final NexusPhylogeniesParser parser = new NexusPhylogeniesParser();
            parser.setParseBeastStyleExtendedTags( true );
            final Phylogeny[] phys = ParserBasedPhylogenyFactory.getInstance().create( file, parser );
            if ( ( phys == null ) || ( phys.length != 1 ) || ( phys[ 0 ] == null ) || phys[ 0 ].isEmpty() ) {
                return fail( file_name + " did not yield exactly one non-empty tree" );
            }
            return phys[ 0 ];
        }
        catch ( final Exception e ) {
            return fail( file_name + " could not be read: " + e.getMessage() );
        }
    }

    /** No internal node carries a taxonomy, so the tree is ready for "Infer Ancestor Taxonomies" to fill them. */
    private static boolean internalNodesHaveNoTaxonomy( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        for( final Iterator<PhylogenyNode> it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( !n.isExternal() && n.getNodeData().isHasTaxonomy() ) {
                return note( file_name + " internal nodes must carry NO taxonomy (ready for ancestral inference)" );
            }
        }
        return true;
    }

    /** The internal-taxa demo: offline (no service), the check reads the tips' fields and finds exactly one
     *  consistent annotation, one wrong rank (genus Felidae -> family), one wrong taxon (Rodentia -> Carnivora) and
     *  one not shared by all tips (Muridae -> Mammalia): the three corrections the catalogue quotes. */
    private static boolean internalTaxaCheckFinds( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        final java.util.List<org.forester.analysis.InternalTaxonomyAudit.Finding> findings = org.forester.analysis.InternalTaxonomyAudit
                .audit( phy, TreePanelUtil.tipLineages( phy, null ), null );
        final java.util.Map<org.forester.analysis.InternalTaxonomyAudit.Verdict, Integer> counts = org.forester.analysis.InternalTaxonomyAudit
                .countByVerdict( findings );
        if ( ( findings.size() != 4 ) || ( counts.get( org.forester.analysis.InternalTaxonomyAudit.Verdict.OK ) != 1 )
                || ( counts.get( org.forester.analysis.InternalTaxonomyAudit.Verdict.WRONG_RANK ) != 1 )
                || ( counts.get( org.forester.analysis.InternalTaxonomyAudit.Verdict.WRONG_TAXON ) != 1 )
                || ( counts.get( org.forester.analysis.InternalTaxonomyAudit.Verdict.NOT_SHARED_BY_ALL_TIPS ) != 1 ) ) {
            return note( file_name + ": expected 1 consistent, 1 wrong rank, 1 wrong taxon, 1 not shared; got "
                    + org.forester.analysis.InternalTaxonomyAudit.summary( findings ) );
        }
        final java.util.Set<String> proposed = new java.util.TreeSet<String>();
        for( final org.forester.analysis.InternalTaxonomyAudit.Finding f : findings ) {
            if ( f.hasProposal() ) {
                proposed.add( f.getProposed() );
            }
        }
        if ( !proposed.equals( new java.util.TreeSet<String>( java.util.Arrays.asList( "family Felidae", "order Carnivora", "class Mammalia" ) ) ) ) {
            return note( file_name + ": the three proposals must be family Felidae, order Carnivora, class Mammalia; got " + proposed );
        }
        return true;
    }

    /** The lineage-fields demo: no node carries a taxonomy at {@code rank}, every tip is placed by its own
     *  {@code ncbi:<rank>} field from the tree source alone, the clades number {@code groups}, and not even an online
     *  source would look anything up. */
    private static boolean placesFromFields( final String file_name, final String rank, final int groups ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        for( final Iterator<PhylogenyNode> it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( n.getNodeData().isHasTaxonomy() && rank.equals( n.getNodeData().getTaxonomy().getRank() ) ) {
                return note( file_name + ": no node may carry a taxonomy at '" + rank + "' (the fields must do the placing)" );
            }
        }
        final java.util.Map<PhylogenyNode, TaxonPlacement> p = TreePanelUtil.placeNodes( phy, rank, null, TaxonSource.TREE );
        for( final PhylogenyNode tip : phy.getExternalNodes() ) {
            if ( ( p.get( tip ) == null ) || ( p.get( tip ).getSource() != TaxonPlacement.Source.OWN_METADATA ) ) {
                return note( file_name + ": every tip must be placed by its own field at '" + rank + "'; " + tip.getName()
                        + " got " + p.get( tip ) );
            }
        }
        final int bands = TreePanelUtil.cladeBands( phy, rank, null, null, null, TaxonSource.TREE ).size();
        if ( bands != groups ) {
            return note( file_name + ": expected " + groups + " clades at '" + rank + "', got " + bands );
        }
        if ( !TreePanelUtil.unresolvedTipTaxa( phy, rank, null, TaxonSource.DATABASE ).isEmpty() ) {
            return note( file_name + ": a tip placed by its field must never be looked up" );
        }
        return true;
    }

    /** The demo's deliberately WRONG internal annotation ({@code taxon} over a clade whose tips carry another
     *  order) is what the per-tip report exists to show: from the tree's own annotations, at {@code rank}, every tip
     *  is placed, nothing is looked up, and exactly that annotation is reported as ignored -- the count the demo
     *  catalogue quotes. */

    /** The two-priority Color-by (Christian, 2026-10-27): the pair's full tree opens on its genus although Host
     *  OUTSCORES it (asserted, else the pair shows nothing); the sparse twin, genus on 4 of 13 tips, opens on Host
     *  with genus below Year. The counts the descriptions quote (13 tips, 3 genera, 10 hosts, 4 tips) are asserted. */
    private static boolean colorByRankPriorityPairOk( final String full_name, final String sparse_name ) {
        final Phylogeny full = load( full_name );
        final Phylogeny sparse = load( sparse_name );
        if ( ( full == null ) || ( sparse == null ) ) {
            return false;
        }
        final java.util.List<PropertyColorScheme.VisCandidate> cf = PropertyColorScheme.visualizationCandidates( full );
        final PropertyColorScheme.VisCandidate g = PropertyColorScheme.findCandidate( cf, "vipr:Genus" );
        final PropertyColorScheme.VisCandidate h = PropertyColorScheme.findCandidate( cf, "vipr:Host" );
        final PropertyColorScheme.VisCandidate y = PropertyColorScheme.findCandidate( cf, "vipr:Year" );
        if ( ( full.getNumberOfExternalNodes() != 13 ) || ( g == null ) || ( h == null ) || ( y == null ) ) {
            return note( full_name + ": 13 tips with vipr:Genus, vipr:Host and vipr:Year offered; got " + PropertyColorSchemeTest.refsOf( cf ) );
        }
        if ( ( g._values.size() != 3 ) || ( g._coverage != 13 ) || ( h._values.size() != 10 ) || ( h._coverage != 13 )
                || !y._numeric || ( y._values.size() != 13 ) ) {
            return note( full_name + ": 3 genera on all 13 tips, 10 hosts on all 13, 13 distinct numeric years" );
        }
        if ( !( h._score > g._score ) ) {
            return note( full_name + ": Host must OUTSCORE Genus for the pair to show the rule: " + h._score + " vs " + g._score );
        }
        if ( !g._high || h._high || y._high || !PropertyColorSchemeTest.refsOf( cf ).equals( java.util.Arrays.asList( "vipr:Genus", "vipr:Host", "vipr:Year" ) ) ) {
            return note( full_name + ": Genus (high) first, then Host, then Year; got " + PropertyColorSchemeTest.refsOf( cf ) );
        }
        if ( PropertyColorScheme.openingVisualization( cf ) != g ) {
            return note( full_name + ": opens colored by genus" );
        }
        final java.util.List<PropertyColorScheme.VisCandidate> cs = PropertyColorScheme.visualizationCandidates( sparse );
        final PropertyColorScheme.VisCandidate gs = PropertyColorScheme.findCandidate( cs, "vipr:Genus" );
        if ( ( sparse.getNumberOfExternalNodes() != 13 ) || ( gs == null ) || ( gs._coverage != 4 ) || !gs._sparse || gs._high
                || ( gs.tier() != 4 ) ) {
            return note( sparse_name + ": vipr:Genus on 4 of 13 tips, sparse, not high" );
        }
        if ( !PropertyColorSchemeTest.refsOf( cs ).equals( java.util.Arrays.asList( "vipr:Host", "vipr:Year", "vipr:Genus" ) )
                || !"vipr:Host".equals( PropertyColorScheme.openingVisualization( cs )._ref ) ) {
            return note( sparse_name + ": Host, Year, Genus and opens on Host; got " + PropertyColorSchemeTest.refsOf( cs ) );
        }
        return true;
    }

    /**
     * clade-boxes.xml and clade-boxes-crowded.xml have what their README rows say: 22 coronaviruses in 5 genus clades,
     * every tip with a host and a numeric genome length, the 4 deltacoronaviruses on zero-length branches, a saved
     * figure opening unrooted with named boxes coloured by host; and 150 picornaviruses in 13 genus clades, 6 of them
     * one tip, two such pairs side by side, opening rectangular with named boxes. (How they DRAW: CladeBoxesTest.)
     */
    private static boolean cladeBoxesOk() {
        final Phylogeny phy = load( "clade-boxes.xml" );
        final Phylogeny crowded = load( "clade-boxes-crowded.xml" );
        if ( ( phy == null ) || ( crowded == null ) ) {
            return false;
        }
        final java.util.List<CladeBand> bands = TreePanelUtil.cladeBands( phy, "genus", null, null, null, TaxonSource.TREE );
        if ( ( phy.getNumberOfExternalNodes() != 22 ) || ( bands.size() != 5 ) ) {
            return note( "clade-boxes.xml: 22 tips in 5 genus clades, got " + phy.getNumberOfExternalNodes() + " / "
                    + bands.size() );
        }
        for( final PhylogenyNode tip : phy.getExternalNodes() ) {
            final org.forester.phylogeny.data.PropertiesList p = tip.getNodeData().getProperties();
            if ( ( p == null ) || p.getProperties( "vipr:Host" ).isEmpty() || p.getProperties( "vipr:Genome_kb" ).isEmpty()
                    || !"xsd:decimal".equals( p.getProperties( "vipr:Genome_kb" ).get( 0 ).getDataType() ) ) {
                return note( "clade-boxes.xml: every tip has a vipr:Host and a numeric vipr:Genome_kb; " + tip.getName() );
            }
        }
        int on_root = 0;
        for( final CladeBand b : bands ) {
            if ( "Deltacoronavirus".equals( b.getTaxon() ) ) {
                for( final PhylogenyNode tip : b.getRoot().getAllExternalDescendants() ) {
                    on_root += ( ( tip.getParent() == b.getRoot() ) && ( tip.getDistanceToParent() == 0 ) ) ? 1 : 0;
                }
            }
        }
        if ( on_root != 4 ) {
            return note( "clade-boxes.xml: the 4 deltacoronaviruses sit on zero-length branches off their clade's root, got "
                    + on_root );
        }
        final FigureSpec f = FigureSpec.readFrom( phy );
        if ( ( f == null ) || !"UNROOTED".equals( f.get( "layout" ) ) || !"BOXES".equals( f.get( "clademode" ) )
                || !"labels".equals( f.get( "cladenames" ) ) || !"vipr:Host".equals( f.get( "colorby" ) )
                || !"genus~VERTICAL".equals( f.get( "cladelevels" ) ) ) {
            return note( "clade-boxes.xml: opens unrooted, genus boxes named, coloured by host; got "
                    + ( ( f == null ) ? null : f.toPropertyValue() ) );
        }
        final java.util.List<CladeBand> cb = TreePanelUtil.cladeBands( crowded, "genus", null, null, null, TaxonSource.TREE );
        int one_tip = 0;
        for( final CladeBand b : cb ) {
            one_tip += b.getRoot().isExternal() ? 1 : 0;
        }
        if ( ( crowded.getNumberOfExternalNodes() != 150 ) || ( cb.size() != 13 ) || ( one_tip != 6 ) ) {
            return note( "clade-boxes-crowded.xml: 150 tips in 13 genus clades, 6 of one tip; got "
                    + crowded.getNumberOfExternalNodes() + " / " + cb.size() + " / " + one_tip );
        }
        // side by side: consecutive tips that are each a one-tip genus (Hepato|Parecho, Cardio|Seneca|Tremo)
        int pairs = 0;
        final java.util.List<PhylogenyNode> tips = crowded.getExternalNodes();
        for( int i = 1; i < tips.size(); ++i ) {
            pairs += ( isOneTipGenus( cb, tips.get( i - 1 ) ) && isOneTipGenus( cb, tips.get( i ) ) ) ? 1 : 0;
        }
        if ( pairs != 3 ) {
            return note( "clade-boxes-crowded.xml: one-tip genera side by side, 3 neighbouring pairs; got " + pairs );
        }
        final FigureSpec g = FigureSpec.readFrom( crowded );
        if ( ( g == null ) || !"RECTANGULAR".equals( g.get( "layout" ) ) || !"labels".equals( g.get( "cladenames" ) )
                || !"BOXES".equals( g.get( "clademode" ) ) ) {
            return note( "clade-boxes-crowded.xml: opens rectangular, genus boxes named; got "
                    + ( ( g == null ) ? null : g.toPropertyValue() ) );
        }
        return true;
    }

    /**
     * clade-boxes-with-brackets.xml has what its README row says: 24 carnivores in 12 genera (5 of them one tip) and
     * 5 families, every tip with an ncbi:genus and an ncbi:family, every family of two tips or more, and a saved figure
     * opening rectangular with the genera as shaded boxes named in the legend and the families as brackets. (How they
     * DRAW together: CladeLevelsRenderTest.)
     */
    private static boolean cladeBoxesWithBracketsOk() {
        final Phylogeny phy = load( "clade-boxes-with-brackets.xml" );
        if ( phy == null ) {
            return false;
        }
        final java.util.List<CladeBand> genera = TreePanelUtil.cladeBands( phy, "genus", null, null, null, TaxonSource.TREE );
        final java.util.List<CladeBand> families = TreePanelUtil.cladeBands( phy, "family", null, null, null, TaxonSource.TREE );
        int one_tip = 0;
        for( final CladeBand b : genera ) {
            one_tip += b.getRoot().isExternal() ? 1 : 0;
        }
        if ( ( phy.getNumberOfExternalNodes() != 24 ) || ( genera.size() != 12 ) || ( one_tip != 5 )
                || ( families.size() != 5 ) ) {
            return note( "clade-boxes-with-brackets.xml: 24 tips in 12 genera (5 of one tip) and 5 families, got "
                    + phy.getNumberOfExternalNodes() + " / " + genera.size() + " / " + one_tip + " / " + families.size() );
        }
        for( final CladeBand b : families ) {
            if ( b.getRoot().isExternal() ) {
                return note( "clade-boxes-with-brackets.xml: every family has two tips or more (its bracket is drawn); "
                        + b.getTaxon() + " has one" );
            }
        }
        for( final PhylogenyNode tip : phy.getExternalNodes() ) {
            final org.forester.phylogeny.data.PropertiesList p = tip.getNodeData().getProperties();
            if ( ( p == null ) || p.getProperties( "ncbi:genus" ).isEmpty() || p.getProperties( "ncbi:family" ).isEmpty() ) {
                return note( "clade-boxes-with-brackets.xml: every tip has an ncbi:genus and an ncbi:family; " + tip.getName() );
            }
        }
        final FigureSpec f = FigureSpec.readFrom( phy );
        if ( ( f == null ) || !"RECTANGULAR".equals( f.get( "layout" ) ) || !"BRACKETS".equals( f.get( "clademode" ) )
                || !"legend".equals( f.get( "cladenames" ) )
                || !"genus~VERTICAL~BOXES|family~VERTICAL~BRACKETS".equals( f.get( "cladelevels" ) ) ) {
            return note( "clade-boxes-with-brackets.xml: opens rectangular, genus boxes named in the legend inside family "
                    + "brackets; got " + ( ( f == null ) ? null : f.toPropertyValue() ) );
        }
        return true;
    }

    private static boolean isOneTipGenus( final java.util.List<CladeBand> bands, final PhylogenyNode tip ) {
        for( final CladeBand b : bands ) {
            if ( b.getRoot() == tip ) {
                return true;
            }
        }
        return false;
    }

    private static boolean rankNoVoteOk( final String file_name ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        final java.util.Map<PhylogenyNode, TaxonPlacement> p = TreePanelUtil.placeNodes( phy, "genus", null, TaxonSource.TREE );
        int placed = 0;
        for( final PhylogenyNode tip : phy.getExternalNodes() ) {
            if ( p.get( tip ).isPlaced() ) {
                ++placed;
            }
        }
        if ( ( phy.getNumberOfExternalNodes() != 11 ) || ( placed != 10 ) ) {
            return note( file_name + ": 11 tips, 10 placed at genus; got " + phy.getNumberOfExternalNodes() + " / " + placed );
        }
        final TaxonPlacement andes = p.get( phy.getNode( "Andes virus" ) );
        final TaxonPlacement lacrosse = p.get( phy.getNode( "La Crosse virus" ) );
        final TaxonPlacement hantaan = p.get( phy.getNode( "Hantaan virus" ) );
        if ( andes.isPlaced() || !lacrosse.isPlaced() || ( lacrosse.getSource() != TaxonPlacement.Source.ANCESTOR_ANNOTATION )
                || ( hantaan.getSource() != TaxonPlacement.Source.OWN_METADATA ) || !"field vipr:Genus".equals( hantaan.getDetail() ) ) {
            return note( file_name + ": Andes unplaced, La Crosse by its ancestor, Hantaan by its vipr:Genus field; got " + andes + " / "
                    + lacrosse + " / " + hantaan );
        }
        final java.util.List<CladeBand> bands = TreePanelUtil.cladeBands( phy, "genus", null, null, null, TaxonSource.TREE );
        if ( bands.size() != 4 ) {
            return note( file_name + ": 4 clades at genus, got " + bands.size() );
        }
        for( final CladeBand b : bands ) {
            if ( "Orthohantavirus".equals( b.getTaxon() ) && !b.getRoot().getAllExternalDescendants().contains( phy.getNode( "Andes virus" ) ) ) {
                return note( file_name + ": the Orthohantavirus clade must sweep Andes virus in" );
            }
        }
        final java.util.List<String> offered = new java.util.ArrayList<String>();
        for( final RankSourcePanel.Coverage c : RankSourcePanel.coverage( phy, null, TaxonSource.TREE ) ) {
            offered.add( c.label );
        }
        if ( !offered.equals( java.util.Arrays.asList( "genus", "Lineage_L1" ) ) ) {
            return note( file_name + ": the tree source offers genus and the file's own Lineage_L1, never vipr:Strain; got " + offered );
        }
        if ( !"genus".equals( RankSourcePanel.defaultRank( RankSourcePanel.coverage( phy, null, TaxonSource.TREE ), 20 ) ) ) {
            return note( file_name + ": the chooser opens on genus" );
        }
        final CladeAnnotationReport r = CladeAnnotationReport.of( phy, java.util.Collections.singletonList( "genus" ), null, TaxonSource.TREE );
        if ( ( r.getIgnoredInternalCount() != 1 ) || ( r.getUnplacedCount() != 1 ) || ( r.getConflictCount() != 0 ) ) {
            return note( file_name + ": one contradicted internal node (Phlebovirus), one unplaced tip, no database conflict; got " + r.getSummary() );
        }
        for( final CladeAnnotationReport.Row row : r.getRows() ) {
            if ( row.isInternal() && !( "Phlebovirus".equals( row.getTaxon() ) && row.getNote().contains( "Uukuvirus" ) ) ) {
                return note( file_name + ": the contradicted node is Phlebovirus, against Uukuvirus; got " + row.getTaxon() + " / " + row.getNote() );
            }
        }
        if ( !"Phlebovirus".equals( phy.getNode( "Uukuniemi virus" ).getParent().getNodeData().getTaxonomy().getScientificName() ) ) {
            return note( file_name + ": the contradicted annotation is never corrected" );
        }
        return true;
    }

    private static boolean reportsIgnoredAnnotation( final String file_name, final String rank, final String taxon ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        final CladeAnnotationReport r = CladeAnnotationReport.of( phy, java.util.Collections.singletonList( rank ), null,
                                                                  TaxonSource.TREE );
        if ( ( r.getUnplacedCount() != 0 ) || ( r.getConflictCount() != 0 ) ) {
            return note( file_name + ": from the tree every tip must be placed at '" + rank + "' and nothing conflicts; got "
                    + r.getSummary() );
        }
        if ( r.getIgnoredInternalCount() != 1 ) {
            return note( file_name + ": exactly ONE internal annotation must be reported as ignored; got " + r.getSummary() );
        }
        for( final CladeAnnotationReport.Row row : r.getRows() ) {
            if ( row.isInternal() && !taxon.equals( row.getTaxon() ) ) {
                return note( file_name + ": the ignored annotation must be " + taxon + ", got " + row.getTaxon() );
            }
        }
        return true;
    }

    /** Anti-rot guard for the colorize-by-rank demo: it colorizes OFFLINE (null service) at {@code rank} into
     *  exactly {@code groups} maximal clades / {@code groups} distinct legend taxa, with NO tip needing an online
     *  fetch (every tip self-resolves the rank in-tree). This does NOT exercise the Spine B "tip identity wins over
     *  a wrong ancestor" fix -- that needs a DB, and the demo's tips self-resolve at step 1 (so pre-fix code would
     *  pass this too); the fix guard is {@code TreePanelUtilTest.testTipIdentityWins}. */
    private static boolean colorizesOfflineInto( final String file_name, final String rank, final int groups ) {
        final Phylogeny phy = load( file_name );
        if ( phy == null ) {
            return false;
        }
        if ( !TreePanelUtil.unresolvedTipTaxa( phy, rank, null ).isEmpty() ) {
            return note( file_name + " must colorize at '" + rank + "' OFFLINE (no tip should need an online fetch)" );
        }
        final Map<String, Color> legend = new HashMap<String, Color>();
        final int colored = TreePanelUtil.colorPhylogenyAccordingToRanks( phy, rank, null, legend );
        // groups maximal clades AND groups distinct legend taxa: each tip carries its own order, so each order
        // forms exactly one clade. (An edit that dropped the tips' self-resolving order would change these counts.)
        if ( ( colored != groups ) || ( legend.size() != groups ) ) {
            return note( file_name + " must colorize into " + groups + " clades / " + groups + " distinct taxa at '"
                    + rank + "', got " + colored + " clades / " + legend.size() + " taxa " + legend.keySet() );
        }
        return true;
    }

    /** null-returning failure note for the parse path (so load(...) can bail with a message). */
    private static Phylogeny fail( final String msg ) {
        note( msg );
        return null;
    }

    private static boolean hasTipProperty( final Phylogeny phy, final String ref ) {
        return !tipPropertyValues( phy, ref ).isEmpty();
    }

    /** Distinct values of a given node property across the external nodes (tips). */
    private static java.util.Set<String> tipPropertyValues( final Phylogeny phy, final String ref ) {
        final java.util.Set<String> vals = new java.util.HashSet<>();
        for ( final PhylogenyNode ext : phy.getExternalNodes() ) {
            if ( ext.getNodeData().getProperties() != null ) {
                for ( final org.forester.phylogeny.data.Property p : ext.getNodeData().getProperties()
                        .getProperties() ) {
                    if ( ref.equals( p.getRef() ) ) {
                        vals.add( p.getValue() );
                    }
                }
            }
        }
        return vals;
    }

    /** false-returning failure note for the shape checks. */
    private static boolean note( final String msg ) {
        System.out.println( "  [DemoTreesTest] " + msg );
        return false;
    }

    private DemoTreesTest() {
    }
}
