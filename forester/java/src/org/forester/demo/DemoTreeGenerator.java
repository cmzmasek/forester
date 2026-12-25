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

package org.forester.demo;

import java.io.File;
import java.io.IOException;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.Locale;
import java.util.Map;
import java.util.Random;

import org.forester.io.parsers.phyloxml.PhyloXmlDataFormatException;
import org.forester.io.writers.PhylogenyWriter;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;
import java.util.ArrayList;
import java.util.List;
import org.forester.phylogeny.data.BranchColor;
import org.forester.phylogeny.data.BranchWidth;
import org.forester.phylogeny.data.Confidence;
import org.forester.phylogeny.data.DomainArchitecture;
import org.forester.phylogeny.data.PhylogenyData;
import org.forester.phylogeny.data.ProteinDomain;
import org.forester.phylogeny.data.Sequence;
import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.data.Property.AppliesTo;
import org.forester.phylogeny.data.NodeVisualData;
import org.forester.phylogeny.data.NodeVisualData.NodeFill;
import org.forester.phylogeny.data.NodeVisualData.NodeShape;
import java.awt.Color;
import java.awt.Font;
import org.forester.phylogeny.data.Taxonomy;
import org.forester.phylogeny.data.Accession;
import org.forester.phylogeny.data.Annotation;
import org.forester.phylogeny.data.Date;
import org.forester.phylogeny.data.Distribution;
import org.forester.phylogeny.data.Event;
import org.forester.phylogeny.data.Identifier;
import org.forester.phylogeny.data.Point;
import org.forester.phylogeny.data.Reference;
import org.forester.phylogeny.data.Uri;
import java.math.BigDecimal;
import java.net.URI;

/**
 * Regenerates the synthetic demo trees under {@code forester/demo/}. Each tree is named after the feature it
 * demonstrates and is crafted so a user can load it (File &gt; Open) and immediately try that feature -- see
 * {@code forester/demo/README.md}. Trees are small, synthetic (no data-licensing issues) and deliberately shaped to
 * show the feature at its best.
 *
 * <p>This is a developer tool: it is run once and its committed {@code .xml} output is what ships in the demo gallery
 * (so users need no build step). {@code org.forester.archaeopteryx.DemoTreesTest} smoke-loads every generated file so
 * the demos cannot silently rot. Run from the repo root: {@code java org.forester.demo.DemoTreeGenerator}.
 */
public final class DemoTreeGenerator {

    // exemplary phyloXML types: real numbers are xsd:decimal, categories / free text are xsd:string
    private static final String NUM = "xsd:decimal";
    private static final String TEXT = "xsd:string";
    /** Set while {@link #writeAllQuietly} runs: the per-file lines are for the command line, not for a test's log. */
    private static boolean _quiet = false;

    public static void main( final String[] args ) throws IOException, PhyloXmlDataFormatException {
        final File dir = new File( System.getProperty( "user.dir" ), "forester/demo" );
        if ( !dir.exists() && !dir.mkdirs() ) {
            System.err.println( "could not create demo directory: " + dir.getAbsolutePath() );
            System.exit( 1 );
        }
        writeAll( dir );
        System.out.println( "Wrote demo trees to " + dir.getAbsolutePath() );
    }

    /** Every generated demo, written into {@code dir} -- what {@code main} does, callable by a test that regenerates
     *  into a scratch directory and compares with the shipped files (DemoTreesTest), because a shipped demo can fall
     *  behind its generator when the two are edited in one sitting. Deterministic: two runs write identical bytes. */
    public static void writeAllQuietly( final File dir ) throws IOException, PhyloXmlDataFormatException {
        _quiet = true;
        try {
            writeAll( dir );
        }
        finally {
            _quiet = false;
        }
    }

    public static void writeAll( final File dir ) throws IOException, PhyloXmlDataFormatException {
        write( dir, "size-by-property.xml", sizeByPropertyTree() );
        write( dir, "color-by-property.xml", colorByPropertyTree() );
        write( dir, "color-branches.xml", colorBranchesTree() );
        write( dir, "show-only-matches.xml", showOnlyMatchesTree() );
        write( dir, "color-by-rank-priority.xml", colorByRankPriorityTree( false ) );
        write( dir, "color-by-rank-priority-sparse.xml", colorByRankPriorityTree( true ) );
        write( dir, "annotation-columns.xml", annotationColumnsTree() );
        write( dir, "label-properties.xml", labelPropertiesTree() );
        write( dir, "symbol-columns.xml", symbolColumnsTree() );
        write( dir, "stacked-bar-columns.xml", stackedBarColumnsTree() );
        write( dir, "colorize-by-rank.xml", colorizeByRankTree() );
        write( dir, "ncbi-lineage-metadata.xml", ncbiLineageMetadataTree() );
        write( dir, "internal-taxa-check.xml", internalTaxaCheckTree() );
        write( dir, "rank-no-vote.xml", rankNoVoteTree() );
        write( dir, "clade-boxes.xml", cladeBoxesTree() );
        write( dir, "clade-boxes-crowded.xml", cladeBoxesCrowdedTree() );
        write( dir, "clade-boxes-with-brackets.xml", cladeBoxesWithBracketsTree() );
        write( dir, "infer-ancestor-taxonomies.xml", inferAncestorTaxonomiesTree() );
        write( dir, "gene-duplication.xml", reconciliationGeneTree() );
        write( dir, "bat-phylogeny.xml", batSpeciesTree() );
        write( dir, "animal-tree-of-life.xml", animalTreeOfLife() );
        write( dir, "lagomorph-time-tree.xml", lagomorphTimeTree() );
        write( dir, "scale-axis.xml", scaleAxisTree() );
        write( dir, "long-branch-break.xml", longBranchBreakTree() );
        write( dir, "date-in-labels.xml", dateInLabelsTree() );
        write( dir, "node-hpd-bars.xml", hpdBarsTree() );
        write( dir, "dinosaur-time-tree.xml", dinosaurTimeTree() );
        write( dir, "late-cretaceous-stages.xml", lateCretaceousTree() );
        write( dir, "fossil-range-bars.xml", fossilRangeTree() );
        write( dir, "ammonite-time-tree.xml", ammoniteTimeTree() );
        write( dir, "tree-of-life-deep-time.xml", deepTimeTree() );
        write( dir, "sars-cov-2-time-tree.xml", sarsCov2TimeTree() );
        write( dir, "zebra-stripes.xml", zebraStripesTree() );
        write( dir, "reverse-tip-order.xml", reverseTipOrderTree() );
        write( dir, "root-on-top.xml", rootOnTopTree() );
        write( dir, "not-rerootable.xml", notRerootableTree() );
        write( dir, "branch-events.xml", branchEventsTree( true ) );
        write( dir, "branch-events-none.xml", branchEventsTree( false ) );
        write( dir, "unrooted-node-data.xml", unrootedNodeDataTree() );
        write( dir, "domain-architectures.xml", domainArchitecturesTree() );
        write( dir, "heatmap-matrix.xml", heatmapMatrixTree() );
        write( dir, "import-annotations.xml", importAnnotationsTree() );
        write( dir, "alignment.xml", alignmentShown( alignmentTree() ) );
        write( dir, "crowded-tracks.xml", alignmentShown( crowdedTracksTree() ) );
        write( dir, "sequence-logo.xml", alignmentShown( sequenceLogoTree() ) );
        write( dir, "zero-length-nest.xml", zeroLengthNestTree() );
        write( dir, "radial-numbers-fit.xml", fullNames( radialNumbersTree( 10, true ) ) );
        write( dir, "radial-numbers-crowded.xml", fullNames( radialNumbersTree( 32, false ) ) );
        write( dir, "numbers-give-way.xml", fullNames( numbersAndNamesTree( true ) ) );
        write( dir, "numbers-keep-their-place.xml", fullNames( numbersAndNamesTree( false ) ) );
        write( dir, "radial-labels-fit.xml", fullNames( radialLabelsTree( 12, true ) ) );
        write( dir, "radial-labels-crowded.xml", fullNames( radialLabelsTree( 96, false ) ) );
        write( dir, "gtdb-genomes.xml", gtdbGenomeTree() );
        writeText( dir, "gtdb-classifications.tsv", gtdbClassificationsTsv() );
        writeText( dir, "import-annotations.csv", importAnnotationsCsv() );
        final TreeAndTable pangenome = pangenome(); // ONE simulation -> the tree and its table
        write( dir, "pangenome-presence-absence.xml", pangenome._tree );
        writeText( dir, "pangenome-presence-absence.tsv", pangenome._tsv );
        final TreeAndTable sparse = sparseAccessoryGenome();
        write( dir, "sparse-accessory-genome.xml", sparse._tree );
        writeText( dir, "sparse-accessory-genome.tsv", sparse._tsv );
        write( dir, "search-emphasis.xml", searchEmphasisTree() );
        write( dir, "node-visual-styles.xml", nodeVisualStylesTree() );
        write( dir, "node-click-targets.xml", nodeClickTargetsTree() );
        write( dir, "node-data-editor.xml", nodeDataEditorTree() );
        write( dir, "node-data-links.xml", nodeDataLinksTree() );
        write( dir, "node-data-links-none.xml", nodeDataLinksNoneTree() );
        write( dir, "genome-regions-none.xml", genomeRegionsNoneTree() );
        write( dir, "saved-figure.xml", savedFigureTree( true ) );
        write( dir, "saved-figure-none.xml", savedFigureTree( false ) );
        write( dir, "tree-properties.xml", treePropertiesTree() );
        writeText( dir, "beast-annotations.nex", beastAnnotationsNexus() );
        writeText( dir, "beast-rate-missing.nex", beastRateMissingNexus() );
        writeText( dir, "beast-date-missing.nex", beastDateMissingNexus() );
        writeText( dir, "beast-negative-span.nex", beastNegativeSpanNexus() );
        writeText( dir, "nextstrain-div-missing.nex", nextstrainDivMissingNexus() );
        writeText( dir, "beast-length-missing.nex", beastLengthMissingNexus() );
        writeText( dir, "beast-rates-zero.nex", beastRatesZeroNexus() );
        writeText( dir, "beast-rate-spelling.nex", beastRateSpellingNexus() );
        writeText( dir, "nextstrain-div-spelling.nex", nextstrainDivSpellingNexus() );
        writeText( dir, "beast-lengths-not-heights.nex", beastLengthsNotHeightsNexus() );
        writeText( dir, "nextstrain-nexus.nex", nextstrainNexus() );
        writeText( dir, "clock-plot.nex", clockPlotNexus( false ) );
        writeText( dir, "clock-plot-one-date.nex", clockPlotNexus( true ) );
        write( dir, "root-to-tip.xml", rootToTipTree( false ) );
        write( dir, "root-to-tip-tip-undated.xml", rootToTipTree( true ) );
        write( dir, "best-clock-root.xml", bestClockRootTree( false ) );
        write( dir, "best-clock-root-none.xml", bestClockRootTree( true ) );
        writeText( dir, "treetime-nexus.nex", treeTimeNexus( true ) );
        writeText( dir, "treetime-divergence.nex", treeTimeNexus( false ) );
        writeText( dir, "treetime-tree.nwk", treeTimeNewick() );
        writeText( dir, "mrbayes-consensus.con.tre", mrBayesConsensus() );
        writeText( dir, "beast-tip-dates.nex", beastTipDatesNexus() );
        writeText( dir, "newick-time-tree.nwk", newickTimeTree() );
        writeText( dir, "newick-divergence-tree.nwk", newickDivergenceTree() );
        write( dir, "ancestral-pie-charts.xml", ancestralPieChartsTree() );
        write( dir, "tanglegram-tree-a.xml", tanglegramTreeA() );
        write( dir, "tanglegram-tree-b.xml", tanglegramTreeB() );
        write( dir, "tanglegram-gene-tree.xml", tanglegramGeneTree() );
        write( dir, "tanglegram-species-tree.xml", tanglegramSpeciesTree() );
        write( dir, "tanglegram-host-tree.xml", tanglegramHostTree() );
        write( dir, "tanglegram-parasite-tree.xml", tanglegramParasiteTree() );
        writeText( dir, "tanglegram-association.tsv", tanglegramAssociationTsv() );
    }

    private static void write( final File dir, final String file_name, final Phylogeny phy ) throws IOException {
        new PhylogenyWriter().toPhyloXML( phy, 0, new File( dir, file_name ) );
        if ( !_quiet ) {
            System.out.println( "  " + file_name + " (" + phy.getNumberOfExternalNodes() + " tips)" );
        }
    }

    // ----- "BEAST / BEAST X output": a small time-calibrated NEXUS tree with FigTree-style [&...] annotations
    //       (posterior support, node height + 95% HPD interval, per-branch rate). Open it to see the annotations
    //       parsed into HPD bars, posterior support, and a Color-by 'beast:rate' gradient. Hand-authored NEXUS
    //       (not phyloXML), written verbatim -- an ultrametric 5-tip tree (tip heights 0, root height 2.1).
    private static String beastAnnotationsNexus() {
        return "#NEXUS\n" + "BEGIN TREES;\n" + "\tTREE beast_demo = [&R] ("
                + "(isolate_A[&!color=#-8381639,height=0.0,rate=0.0031]:1.2,isolate_B[&height=0.0,rate=0.0028]:1.2)"
                + "[&posterior=0.99,height=1.2,height_95%_HPD={0.95,1.5},rate=0.0030]:0.9,"
                + "(isolate_C[&height=0.0,rate=0.0026]:0.8,"
                + "(isolate_D[&height=0.0,rate=0.0035]:0.5,isolate_E[&height=0.0,rate=0.0033]:0.5)"
                + "[&!color=#-8381639,posterior=0.92,height=0.5,height_95%_HPD={0.35,0.7},rate=0.0034]:0.3)"
                + "[&posterior=0.81,height=0.8,height_95%_HPD={0.6,1.1},rate=0.0029]:1.3)"
                + "[&posterior=1.0,height=2.1,height_95%_HPD={1.8,2.5},rate=0.0030];\n" + "END;\n";
    }

    // ----- "A BEAST tree with one branch left unrated": beast-annotations.nex with exactly ONE thing taken out --
    //       isolate_C's rate. The Time | Div switch derives divergence as rate x time, so it is offered only to a
    //       tree that states a rate on EVERY branch: beast-annotations.nex is offered it, this file is not. The
    //       pair that a rule which REFUSES something ships with.
    private static String beastRateMissingNexus() {
        return replaceTheOne( replaceTheOne( beastAnnotationsNexus(), "isolate_C[&height=0.0,rate=0.0026]",
                                             "isolate_C[&height=0.0]" ),
                              "TREE beast_demo =", "TREE beast_rate_missing =" );
    }

    /** {@code text} with its ONE occurrence of {@code what} replaced by {@code by}; the twin of a pair differs from
     *  its original by exactly what is named, or the generator stops. */
    private static String replaceTheOne( final String text, final String what, final String by ) {
        if ( ( text.indexOf( what ) < 0 ) || ( text.indexOf( what ) != text.lastIndexOf( what ) ) ) {
            throw new IllegalStateException( "must occur exactly once: " + what );
        }
        return text.replace( what, by );
    }

    // ----- "A BEAST tree with one node left undated": beast-annotations.nex with exactly ONE thing taken out --
    //       isolate_B's height. Time | Div is offered only when both layouts can state EVERY branch; the time layout
    //       cannot state isolate_B's, so the switch is not offered (it was, while a majority of dated branches was
    //       enough, and drew that branch at length 0).
    private static String beastDateMissingNexus() {
        return replaceTheOne( replaceTheOne( beastAnnotationsNexus(), "isolate_B[&height=0.0,rate=0.0028]",
                                             "isolate_B[&rate=0.0028]" ),
                              "TREE beast_demo =", "TREE beast_date_missing =" );
    }

    // ----- "A node dated before its parent": beast-annotations.nex with the (D,E) node moved from height 0.5 to 0.85,
    //       0.05 OLDER than its parent (0.8) -- what a summary tree's median heights do in real files (35 of the 1372
    //       branches of one influenza tree). Its branch is stated at -0.05. Time keeps the sign, so the lengths
    //       from the root add up to each node's own date; Div states 0. (The window draws a negative length at 0.)
    private static String beastNegativeSpanNexus() {
        String s = beastAnnotationsNexus();
        s = replaceTheOne( s, "(isolate_D[&height=0.0,rate=0.0035]:0.5,isolate_E[&height=0.0,rate=0.0033]:0.5)",
                           "(isolate_D[&height=0.0,rate=0.0035]:0.85,isolate_E[&height=0.0,rate=0.0033]:0.85)" );
        s = replaceTheOne( s, "posterior=0.92,height=0.5,height_95%_HPD={0.35,0.7},rate=0.0034]:0.3)",
                           "posterior=0.92,height=0.85,height_95%_HPD={0.7,1.0},rate=0.0034]:-0.05)" );
        return replaceTheOne( s, "TREE beast_demo =", "TREE beast_negative_span =" );
    }

    // ----- "A branch that states no length": beast-annotations.nex with exactly ONE thing taken out -- the length of
    //       isolate_C's branch. Time shows the lengths a tree states, and divergence is a rate times them: a branch
    //       without one cannot be stated by either layout, so the switch is not offered.
    private static String beastLengthMissingNexus() {
        return replaceTheOne( replaceTheOne( beastAnnotationsNexus(), "isolate_C[&height=0.0,rate=0.0026]:0.8,",
                                             "isolate_C[&height=0.0,rate=0.0026]," ),
                              "TREE beast_demo =", "TREE beast_length_missing =" );
    }

    // ----- "Every rate 0": beast-annotations.nex with each of its nine rates written 0. Every branch states a rate,
    //       but divergence is 0 along every one of them: a picture of nothing, which is not offered.
    private static String beastRatesZeroNexus() {
        final String full = beastAnnotationsNexus();
        final String zero = full.replaceAll( "rate=0\\.00[0-9]+", "rate=0" );
        int rates = 0;
        for( int i = zero.indexOf( "rate=0" ); i >= 0; i = zero.indexOf( "rate=0", i + 1 ) ) {
            ++rates;
        }
        if ( ( rates != 9 ) || zero.contains( "rate=0." ) ) {
            throw new IllegalStateException( "beast-annotations.nex must state nine rates, all to be written 0; got " + rates );
        }
        return replaceTheOne( zero, "TREE beast_demo =", "TREE beast_rates_zero =" );
    }

    // ----- "A rate that is not written as a number": beast-annotations.nex with isolate_C's rate written 0.0026d, the
    //       way a Java program may print a double. A rate is a plain decimal number, with or without an exponent
    //       (joint with Archaeopteryx.js); anything else is no rate, and one branch without a rate is enough.
    private static String beastRateSpellingNexus() {
        return replaceTheOne( replaceTheOne( beastAnnotationsNexus(), "isolate_C[&height=0.0,rate=0.0026]",
                                             "isolate_C[&height=0.0,rate=0.0026d]" ),
                              "TREE beast_demo =", "TREE beast_rate_spelling =" );
    }

    // ----- "Lengths that are not the gaps between the heights": beast-annotations.nex with isolate_A's branch stated
    //       at 1.407 while its two nodes are dated 1.2 apart -- what a summary tree does when its lengths and its
    //       median heights are two summaries of one posterior. Time is the tree that was opened: 1.407, before the
    //       switch is pressed and after; divergence is 0.0031 x 1.407.
    private static String beastLengthsNotHeightsNexus() {
        return replaceTheOne( replaceTheOne( beastAnnotationsNexus(), "(isolate_A[&!color=#-8381639,height=0.0,rate=0.0031]:1.2,",
                                             "(isolate_A[&!color=#-8381639,height=0.0,rate=0.0031]:1.407," ),
                              "TREE beast_demo =", "TREE beast_lengths_not_heights =" );
    }

    // ----- "A recorded divergence left out on one node": nextstrain-nexus.nex with exactly ONE thing taken out --
    //       the div of A/Dakar/8/2016. The divergence layout cannot state that tip's branch, so Time | Div is not
    //       offered; the tree opens and stays in time, as its twin opens.
    private static String nextstrainDivMissingNexus() {
        return replaceTheOne( nextstrainNexus(), "country=Senegal,div=0.0189]", "country=Senegal]" );
    }

    // ----- "A recorded divergence that is not written as a number": nextstrain-nexus.nex with the div of
    //       A/Dakar/8/2016 written 0.0189d. A recorded divergence is a plain decimal number, as a rate is (joint with
    //       Archaeopteryx.js): the reader keeps this one as text (beast:div), and one node without a recorded
    //       divergence is enough for no divergence layout.
    private static String nextstrainDivSpellingNexus() {
        return replaceTheOne( nextstrainNexus(), "country=Senegal,div=0.0189]", "country=Senegal,div=0.0189d]" );
    }

    // ----- "Ancestral-state pie charts": a BEAST-style phylogeography tree. Each TIP carries its single sampled
    //       location (beast:location); each INTERNAL node carries a posterior distribution over locations
    //       (beast:location_set + beast:location_set_prob), as a BEAST discrete-trait analysis produces. Load ->
    //       "Ancestral pie: location" to draw a per-node pie (wedges = state probabilities; tips = solid discs).
    private static Phylogeny ancestralPieChartsTree() {
        // three-tip regional clades; each internal node a posterior over {Africa, Americas, Asia, Europe}
        final PhylogenyNode africa = pieInternal( 0.05, "{Africa,Europe}", "{0.9,0.1}",
                locTip( "EPI_ISL_401", "Africa" ), locTip( "EPI_ISL_402", "Africa" ), locTip( "EPI_ISL_403", "Africa" ) );
        final PhylogenyNode europe = pieInternal( 0.05, "{Europe,Africa,Asia}", "{0.7,0.2,0.1}",
                locTip( "EPI_ISL_511", "Europe" ), locTip( "EPI_ISL_512", "Europe" ), locTip( "EPI_ISL_513", "Europe" ) );
        final PhylogenyNode asia = pieInternal( 0.05, "{Asia,Europe}", "{0.8,0.2}",
                locTip( "EPI_ISL_621", "Asia" ), locTip( "EPI_ISL_622", "Asia" ), locTip( "EPI_ISL_623", "Asia" ) );
        final PhylogenyNode americas = pieInternal( 0.05, "{Americas,Europe,Asia}", "{0.6,0.3,0.1}",
                locTip( "EPI_ISL_731", "Americas" ), locTip( "EPI_ISL_732", "Americas" ),
                locTip( "EPI_ISL_733", "Americas" ) );
        // deeper internal nodes: increasingly mixed toward the (African) root
        final PhylogenyNode eurasia = pieInternal( 0.04, "{Europe,Asia,Africa}", "{0.45,0.35,0.2}", europe, asia );
        final PhylogenyNode old_world = pieInternal( 0.04, "{Africa,Europe,Asia}", "{0.55,0.3,0.15}", africa, eurasia );
        final PhylogenyNode root = pieInternal( 0.0, "{Africa,Europe,Asia,Americas}", "{0.5,0.25,0.15,0.1}",
                old_world, americas );
        return tree( root, "Ancestral-state pie charts (demo)",
                     "Synthetic BEAST phylogeography tree. Each TIP carries its single sampled location "
                             + "(beast:location); each INTERNAL node carries a posterior distribution over locations "
                             + "(beast:location_set + beast:location_set_prob), as a BEAST discrete-trait / "
                             + "phylogeography analysis produces. Pick \"Ancestral pie: location\" to draw an "
                             + "ancestral-state pie at each node -- wedges sized by state probability, tips as solid "
                             + "single-state discs -- with a state->color legend." );
    }

    /** An internal node with a branch length and a BEAST discrete-trait posterior: a brace-wrapped state set + a
     *  matching probability set (as BEAST writes them), under beast:&lt;trait&gt;_set / beast:&lt;trait&gt;_set_prob. */
    private static PhylogenyNode pieInternal( final double bl, final String state_set, final String prob_set,
                                              final PhylogenyNode... kids ) {
        final PhylogenyNode n = clade( bl, kids );
        cat( n, "beast:location_set", state_set );
        cat( n, "beast:location_set_prob", prob_set );
        return n;
    }

    /** A tip carrying a single observed location (beast:location), rendered as a solid single-state pie disc. */
    private static PhylogenyNode locTip( final String name, final String location ) {
        final PhylogenyNode n = leaf( name );
        cat( n, "beast:location", location );
        return n;
    }

    // ----- "BEAST tip dates": a TreeAnnotator MCC tree of seasonal H3N2, as TreeAnnotator writes it (Taxlabels, a
    //       Translate table, heights without a unit). The tip labels carry the sampling dates, so at load the heights
    //       become calendar dates and the tree opens on the Calendar axis. Dates are converted to heights the way
    //       BEAST does it -- year + (day of year - 1) / days in year -- not the way Archaeopteryx reads a label, so the
    //       demo exercises the tolerance between the two conventions. Two tips were dated only to the month and to the
    //       year; BEAST sampled their dates, so they carry a height HPD: a sampling-date uncertainty. A strict clock:
    //       one rate on every branch, so no Color-by field competes with the time axis the demo is about.
    private record BeastClade(int taxon, double date, double lo, double hi, double posterior, BeastClade... kids) {
    }

    private static final String BEAST_STRICT_CLOCK_RATE = "0.004";

    private static final String[] BEAST_TIP_DATE_TAXA = { "A/Perth/16/2009|2009-07-04",
            "A/Victoria/208/2009|2009-06-02", "A/Brisbane/10/2010|2010-03", "A/Iowa/19/2010|2010-11-09",
            "A/Stockholm/18/2011|2011-03-28", "A/Victoria/361/2011|2011-10-24", "A/Texas/50/2012|2012-04-15",
            "A/Almaty/2958/2013|2013", "A/Switzerland/9715293/2013|2013-12-06", "A/Hong_Kong/4801/2014|2014-02-26" };

    private static String beastTipDatesNexus() {
        final String[] t = BEAST_TIP_DATE_TAXA;
        final BeastClade[] tips = new BeastClade[ t.length ];
        for( int i = 0; i < t.length; ++i ) {
            final String date = t[ i ].substring( t[ i ].indexOf( '|' ) + 1 );
            if ( date.length() == 10 ) { // an exact day: no uncertainty
                final double d = beastDecimalYear( java.time.LocalDate.parse( date ) );
                tips[ i ] = new BeastClade( i + 1, d, d, d, -1 );
            }
            else if ( date.length() == 7 ) { // March 2010, sampled within the month
                final java.time.LocalDate first = java.time.LocalDate.parse( date + "-01" );
                tips[ i ] = new BeastClade( i + 1, beastDecimalYear( first.plusDays( 13 ) ), beastDecimalYear( first ),
                                            beastDecimalYear( first.plusMonths( 1 ) ), -1 );
            }
            else { // 2013, sampled within the year
                tips[ i ] = new BeastClade( i + 1, 2013.48, 2013.03, 2013.97, -1 );
            }
        }
        final BeastClade n8 = new BeastClade( 0, 2013.1, 2012.85, 2013.35, 1.0, tips[ 8 ], tips[ 9 ] );
        final BeastClade n7 = new BeastClade( 0, 2012.3, 2012.0, 2012.6, 0.94, tips[ 7 ], n8 );
        final BeastClade n6 = new BeastClade( 0, 2011.5, 2011.15, 2011.85, 0.88, tips[ 6 ], n7 );
        final BeastClade n5 = new BeastClade( 0, 2010.9, 2010.6, 2011.2, 0.99, tips[ 4 ], tips[ 5 ] );
        final BeastClade n4 = new BeastClade( 0, 2010.4, 2010.05, 2010.75, 0.91, n5, n6 );
        final BeastClade n3 = new BeastClade( 0, 2009.8, 2009.5, 2010.1, 0.97, tips[ 2 ], tips[ 3 ] );
        final BeastClade n2 = new BeastClade( 0, 2009.3, 2008.9, 2009.7, 0.99, n3, n4 );
        final BeastClade n1 = new BeastClade( 0, 2008.9, 2008.55, 2009.25, 1.0, tips[ 0 ], tips[ 1 ] );
        final BeastClade root = new BeastClade( 0, 2008.3, 2007.8, 2008.75, 1.0, n1, n2 );
        final double present = tips[ 9 ].date();
        final StringBuilder sb = new StringBuilder( "#NEXUS\n\nBegin taxa;\n\tDimensions ntax=" + t.length
                + ";\n\tTaxlabels\n" );
        for( final String taxon : t ) {
            sb.append( "\t\t'" ).append( taxon ).append( "'\n" );
        }
        sb.append( "\t\t;\nEnd;\n\nBegin trees;\n\tTranslate\n" );
        for( int i = 0; i < t.length; ++i ) {
            sb.append( "\t\t" ).append( i + 1 ).append( " '" ).append( t[ i ] ).append( '\'' )
                    .append( ( i < ( t.length - 1 ) ) ? ",\n" : "\n;\n" );
        }
        sb.append( "tree TREE1 = [&R] " );
        beastClade( sb, root, Double.NaN, present );
        return sb.append( ";\nEnd;\n" ).toString();
    }

    private static void beastClade( final StringBuilder sb, final BeastClade c, final double parent_date,
                                    final double present ) {
        if ( c.kids().length > 0 ) {
            sb.append( '(' );
            for( int i = 0; i < c.kids().length; ++i ) {
                if ( i > 0 ) {
                    sb.append( ',' );
                }
                beastClade( sb, c.kids()[ i ], c.date(), present );
            }
            sb.append( ')' );
        }
        else {
            sb.append( c.taxon() );
        }
        final String h = plain( present - c.date() );
        sb.append( "[&rate=" ).append( BEAST_STRICT_CLOCK_RATE );
        if ( c.hi() > c.lo() ) {
            sb.append( ",height_95%_HPD={" ).append( plain( present - c.hi() ) ).append( ',' )
                    .append( plain( present - c.lo() ) ).append( '}' );
        }
        sb.append( ",height_median=" ).append( h ).append( ",height=" ).append( h );
        if ( c.posterior() >= 0 ) {
            sb.append( ",posterior=" ).append( c.posterior() );
        }
        sb.append( ']' );
        if ( !Double.isNaN( parent_date ) ) {
            sb.append( ':' ).append( plain( c.date() - parent_date ) );
        }
    }

    // ----- "Newick time tree": what TreeTime and Nextstrain export as a plain .nwk -- branch lengths in YEARS, no
    //       dates anywhere, and the sampling date only in the tip name. Nothing in the file says the lengths are
    //       years; the labels do, because every tip's date minus its distance from the root is the same root date.
    //       Its divergence twin (newick-divergence-tree.nwk) is the same topology with the lengths in substitutions
    //       per site, which must NOT be read as time -- open both.
    private static final String[][] NEWICK_TIME_TIPS = { { "A/Peru/1552/2019", "2019-04-22" },
            { "A/Chile/3821/2019", "2019-09-13" }, { "A/Brazil/7013/2020", "2020-02-06" },
            { "A/Peru/2299/2020", "2020-07-19" }, { "A/Bolivia/1184/2021", "2021-01-28" },
            { "A/Chile/5566/2021", "2021-06-11" }, { "A/Brazil/9902/2021", "2021-11-30" },
            { "A/Peru/3145/2022", "2022-03-04" } };

    private static String newickTimeTree() {
        return newickFromTips( 1.0 ) + "\n";
    }

    /** The same topology and the same labels, with the lengths in substitutions per site: the divergence twin, which
     *  must NOT be read as time. */
    private static String newickDivergenceTree() {
        return newickFromTips( 0.0012 ) + "\n";
    }

    /**
     * The tips joined into a LADDER, each sitting at {@code (its sampling date - the root date) x scale} from the
     * root: scale 1 gives years (a time tree), a small scale substitutions per site (its divergence twin, same
     * topology, same labels). Each tip branches off the trunk at the date of the previously branching one, which is
     * the shape a seasonal-flu or SARS-CoV-2 tree really has, and keeps every branch positive.
     */
    private static String newickFromTips( final double scale ) {
        final double root = decimalYearFromStart( "2018-11-05" );
        final int n = NEWICK_TIME_TIPS.length;
        final double[] d = new double[ n ]; // each tip's distance from the root
        for( int i = 0; i < n; ++i ) {
            d[ i ] = ( decimalYearFromStart( NEWICK_TIME_TIPS[ i ][ 1 ] ) - root ) * scale;
        }
        // the trunk node where tip i branches off sits at the previous tip's distance (the root, 0, for the first)
        final double[] t = new double[ n ];
        for( int i = 1; i < n; ++i ) {
            t[ i ] = d[ i - 1 ];
        }
        StringBuilder sb = new StringBuilder( "(" ).append( tip( n - 2, d[ n - 2 ] - t[ n - 2 ] ) ).append( ',' )
                .append( tip( n - 1, d[ n - 1 ] - t[ n - 2 ] ) ).append( ')' );
        for( int i = n - 3; i >= 0; --i ) {
            sb = new StringBuilder( "(" ).append( tip( i, d[ i ] - t[ i ] ) ).append( ',' ).append( sb ).append( ':' )
                    .append( plain( t[ i + 1 ] - t[ i ] ) ).append( ')' );
        }
        return sb.append( ';' ).toString();
    }

    /** {@code name|date:length} -- the sampling date is in the tip NAME, which is the whole point of these two. */
    private static String tip( final int i, final double length ) {
        return NEWICK_TIME_TIPS[ i ][ 0 ] + "|" + NEWICK_TIME_TIPS[ i ][ 1 ] + ":" + plain( length );
    }

    /** A date as a decimal year counting a day from its start -- what TreeTime and Auspice write. */
    private static double decimalYearFromStart( final String iso ) {
        final java.time.LocalDate d = java.time.LocalDate.parse( iso );
        return d.getYear() + ( ( d.getDayOfYear() - 1.0 ) / d.lengthOfYear() );
    }

    /** A date as BEAST turns it into a decimal year: year + (day of year - 1) / days in year. */
    private static double beastDecimalYear( final java.time.LocalDate d ) {
        return d.getYear() + ( ( d.getDayOfYear() - 1.0 ) / d.lengthOfYear() );
    }

    // ---- Nextstrain / TreeTime / MrBayes: the SHAPES the real producers write (verified against real files) -------

    /** Auspice's "download Nexus" of a TIME tree: lower-case header, the blob BEFORE the length, NODE_ internals, a
     *  __ROOT wrapper, unquoted values with spaces and an apostrophe, num_date + num_date_CI + div. The branch
     *  lengths ARE the num_date differences (years) -- which is what lets the dates stand. */
    private static String nextstrainNexus() {
        final double clock = 0.003; // substitutions per site per year: div = (num_date - root) x clock
        // {name, num_date, country, region, num_date_CI}: most samples are dated exactly (Auspice writes {d,d}); two are
        // dated only to the YEAR, so their sampling date is an inferred value inside a year-wide interval
        final String[][] tip = { { "A/Accra/11/2014", "2014.25", "Ghana", "West Africa", "{2014.25,2014.25}" },
                { "A/Abidjan/3/2015", "2015.6", "C\u00f4te d'Ivoire", "West Africa", "{2015.001,2015.999}" },
                { "A/Dakar/8/2016", "2016.3", "Senegal", "West Africa", "{2016.3,2016.3}" },
                { "A/Nairobi/5/2013", "2013.75", "Kenya", "East Africa", "{2013.001,2013.999}" },
                { "A/Kinshasa/2/2015", "2015.05", "Democratic Republic of the Congo", "Central Africa", "{2015.05,2015.05}" },
                { "A/Kigali/9/2016", "2016.9", "Rwanda", "East Africa", "{2016.9,2016.9}" } };
        final double root = 2010.0;
        final StringBuilder sb = new StringBuilder( "#nexus\nbegin trees;\n  tree one = " );
        sb.append( "(((" ).append( auspiceTip( tip[ 0 ], 2012.0, root, clock, "3c" ) ).append( ",(" )
                .append( auspiceTip( tip[ 1 ], 2013.1, root, clock, "3c.2" ) ).append( ',' )
                .append( auspiceTip( tip[ 2 ], 2013.1, root, clock, "3c.2" ) ).append( ')' )
                .append( auspiceInternal( "NODE_0000002", 2013.1, 2012.0, root, clock, "{2012.6,2013.5}", "West Africa" ) ).append( ')' )
                .append( auspiceInternal( "NODE_0000001", 2012.0, root, root, clock, "{2011.2,2012.7}", "West Africa" ) ).append( ",(" )
                .append( auspiceTip( tip[ 3 ], 2011.5, root, clock, "3b" ) ).append( ",(" )
                .append( auspiceTip( tip[ 4 ], 2012.8, root, clock, "3b" ) ).append( ',' )
                .append( auspiceTip( tip[ 5 ], 2012.8, root, clock, "3b" ) ).append( ')' )
                .append( auspiceInternal( "NODE_0000004", 2012.8, 2011.5, root, clock, "{2012.1,2013.4}", "East Africa" ) ).append( ')' )
                .append( auspiceInternal( "NODE_0000003", 2011.5, root, root, clock, "{2010.6,2012.2}", "East Africa" ) ).append( ')' )
                .append( "NODE_0000000[&num_date=2010,num_date_CI={2008.9,2010.8},div=0]:0)__ROOT[&num_date=2010,div=0]:0;\nend;\n" );
        return sb.toString();
    }

    /**
     * "Clock plot": an Auspice-style Nexus (num_date, div, region on every node; lengths in years) of 20 samples over
     * six years, divergence accumulating at 0.002 substitutions per site per year from a root in 2017, each tip a
     * little off that clock. Two things to find on the plot: ONE OUTLIER (Asia/6/2022, 0.004 above the clock: a
     * sample whose date or sequence is wrong) and FOUR IDENTICAL SAMPLES (Americas/7-10/2023: one date, one
     * divergence), drawn as one dot that names, lights and selects all four.
     * <p>
     * {@code one_date}: the twin the rule REFUSES. The same tree with every tip sampled on 2024.0: Time | Div is still
     * offered (the dates and divergence state every branch), the clock plot is not -- a tree sampled at one moment
     * has no slope to estimate.
     */
    private static String clockPlotNexus( final boolean one_date ) {
        final double root = 2017.0;
        final double clock = 0.002;
        // {name, date, region, offset from the clock in 1e-4 subs/site}; "" closes a clade
        final Object[][] europe = { { "Europe/1/2018", 2018.2, -2 }, { "Europe/2/2018", 2018.6, 3 },
                { "(", 2019.0 }, { "Europe/3/2019", 2019.4, 1 }, { "Europe/4/2020", 2020.1, -3 },
                { "Europe/5/2021", 2021.3, 2 }, { ")" } };
        final Object[][] asia = { { "(", 2019.6 }, { "Asia/1/2020", 2020.0, 4 }, { "Asia/2/2020", 2020.5, -1 },
                { "Asia/3/2021", 2021.0, -4 }, { ")" }, { "(", 2020.9 }, { "Asia/4/2021", 2021.6, 2 },
                { "Asia/5/2022", 2022.2, -2 }, { "Asia/6/2022", 2022.7, 40 }, { ")" } };
        final Object[][] americas = { { "(", 2022.9 }, { "Americas/7/2023", 2023.25, 3 },
                { "Americas/8/2023", 2023.25, 3 }, { "Americas/9/2023", 2023.25, 3 }, { "Americas/10/2023", 2023.25, 3 },
                { ")" }, { "Americas/1/2021", 2021.4, -3 }, { "Americas/2/2022", 2022.1, 1 }, { "(", 2022.0 },
                { "Americas/3/2023", 2023.0, -1 }, { "Americas/4/2023", 2023.6, 2 }, { "Americas/5/2024", 2024.1, -2 },
                { ")" } };
        final StringBuilder sb = new StringBuilder( "#NEXUS\nbegin trees;\n  tree clock_plot = (" );
        sb.append( clockPlotClade( "Europe", 2017.8, europe, root, clock, one_date ) ).append( ',' );
        sb.append( clockPlotClade( "Asia", 2018.5, asia, root, clock, one_date ) ).append( ',' );
        sb.append( clockPlotClade( "Americas", 2020.2, americas, root, clock, one_date ) );
        sb.append( ")ROOT[&num_date=" ).append( plain( root ) ).append( ",div=0]:0;\nend;\n" );
        return sb.toString();
    }

    /** One region's clade of {@link #clockPlotNexus}: its members in order, "(" opening a subclade at a date and ")"
     *  closing it. An internal node sits exactly on the clock; a tip at its offset from it. */
    private static String clockPlotClade( final String region, final double date, final Object[][] members,
                                          final double root, final double clock, final boolean one_date ) {
        final java.util.Deque<StringBuilder> open = new java.util.ArrayDeque<StringBuilder>();
        final java.util.Deque<Double> dates = new java.util.ArrayDeque<Double>();
        open.push( new StringBuilder() );
        dates.push( date );
        for( final Object[] m : members ) {
            final String name = (String) m[ 0 ];
            if ( name.equals( "(" ) ) {
                open.push( new StringBuilder() );
                dates.push( (Double) m[ 1 ] );
            }
            else if ( name.equals( ")" ) ) {
                final double d = dates.pop();
                final String inner = open.pop().toString();
                appendMember( open.peek(), "(" + inner + ")" + clockPlotNode( "NODE_" + region + "_" + plain( d ), d,
                                                                       dates.peek(), region, ( d - root ) * clock ) );
            }
            else {
                final double d = one_date ? 2024.0 : (Double) m[ 1 ];
                final double div = ( ( ( (Double) m[ 1 ] ) - root ) * clock ) + ( ( (Integer) m[ 2 ] ) * 1e-4 );
                appendMember( open.peek(), name + clockPlotNode( null, d, dates.peek(), region, div ) );
            }
        }
        return "(" + open.pop() + ")" + clockPlotNode( "NODE_" + region, date, root, region, ( date - root ) * clock );
    }

    /**
     * "Root-to-tip": a DIVERGENCE tree whose tips alone are dated -- the tree a root-to-tip regression is run on
     * BEFORE dating, to ask whether there is a clock signal worth dating (the second kind of clock plot, joint with
     * Archaeopteryx.js). Sixteen isolates in four clades sampled 2019.6 to 2024.5, branch lengths in
     * substitutions/site accumulating at 0.004 per year from a root in 2018.0 (the ancestors' dates are used to lay
     * the lengths down and never written), each tip a little off that clock (its offset, in 4e-4 subs/site, is the
     * third field). Every tip carries a {@code <date>} (unit "year"); no ancestor does. BY HAND over the tips: means
     * 2022.1 and 0.016375, Sxx 32.58, Sxy 0.12832, Syy 5.1823e-4 -> slope 0.0039386 (the rate), R2 0.975, the line
     * reaches the root (0) at 2017.94; the clade of S, 0.0128 from the root: slope 0.0042136, R2 0.933, its top by
     * the line at 2021.37 (pinned in ClockPlotTest).
     * <p>
     * {@code undated_tip}: the twin the rule REFUSES -- S-3 without its date (and none in its name). A plot that
     * drops tips silently answers a different question than it was asked, so a tree with a gap is not offered one.
     */
    private static Phylogeny rootToTipTree( final boolean undated_tip ) {
        final double rate = 0.004;
        final double root_date = 2018.0;
        final PhylogenyNode root = new PhylogenyNode();
        // a clade: {name, its date, its members}; a tip: {name, date, offset}
        final Object[][] clades = {
                { "P", 2019.0, new Object[][] { { "P-1", 2019.6, 2 }, { "P-2", 2020.3, -3 },
                        { "PQ", 2020.0, new Object[][] { { "P-3", 2021.1, 1 }, { "P-4", 2021.8, -2 } } } } },
                { "Q", 2018.8, new Object[][] { { "Q-1", 2019.9, -1 }, { "Q-2", 2020.9, 3 }, { "Q-3", 2022.4, -2 },
                        { "Q-4", 2022.9, 2 } } },
                { "R", 2020.5, new Object[][] { { "R-1", 2021.5, 4 }, { "R-2", 2022.0, -3 },
                        { "RS", 2022.2, new Object[][] { { "R-3", 2023.1, 1 }, { "R-4", 2023.7, -1 } } } } },
                { "S", 2021.2, new Object[][] { { "S-1", 2022.6, -2 }, { "S-2", 2023.3, 2 }, { "S-3", 2024.0, -3 },
                        { "S-4", 2024.5, 1 } } } };
        for( final Object[] c : clades ) {
            root.addAsChild( rootToTipNode( c, 0, root_date, rate, undated_tip ) );
        }
        final Phylogeny phy = tree( root, "Root-to-tip (demo)",
                                    "A divergence tree (branch lengths in substitutions/site) whose 16 tips carry a "
                                            + "sampling date and whose ancestors carry none: the tree a root-to-tip "
                                            + "regression is run on before dating. The control panel offers the Clock "
                                            + "plot, and no Time | Div, since the tree states no time."
                                            + ( undated_tip ? " Tip S-3 carries no date, so the plot is refused." : "" ) );
        phy.setDistanceUnit( "substitutions/site" );
        return phy;
    }

    /**
     * "Best clock root": {@link #rootToTipTree} with its root in the WRONG place -- on the branch of its youngest
     * tip, S-4 -- so that its clock plot's line is poor, and Tools > Best Clock Root has somewhere better to go (the
     * numbers are pinned in ClockRootTest and DemoTreesTest).
     * <p>
     * {@code none}: the twin the search REFUSES -- the same tips, dates and shape, but every clade's own branch
     * short (0.0005) and every tip's branch LONGER the EARLIER it was sampled (0.002 + 0.004 per year before 2025):
     * the earliest tips are the most diverged, so wherever the line fits best it falls, and there is no clock root to
     * move to.
     */
    private static Phylogeny bestClockRootTree( final boolean none ) {
        final Phylogeny phy = rootToTipTree( false );
        if ( none ) {
            for( final org.forester.phylogeny.iterators.PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext(); ) {
                final PhylogenyNode n = it.next();
                if ( n.isRoot() ) {
                    continue;
                }
                n.setDistanceToParent( n.isInternal() ? 0.0005 : Double.parseDouble(
                        plain( 0.002 + ( ( 2025 - n.getNodeData().getDate().getValue().doubleValue() ) * 0.004 ) ) ) );
            }
        }
        final PhylogenyNode s4 = phy.getNode( "S-4" );
        phy.reRoot( s4, Double.parseDouble( plain( s4.getDistanceToParent() / 2 ) ) );
        phy.recalculateNumberOfExternalDescendants( true );
        phy.setName( none ? "Best clock root: none (demo)" : "Best clock root (demo)" );
        phy.setDescription( "A divergence tree (branch lengths in substitutions/site) whose 16 tips carry a sampling date, "
                + "rooted on the branch of one tip, S-4."
                + ( none ? " Its earliest tips are its most diverged: Tools > Best Clock Root finds no root at which "
                        + "divergence grows with time, says so and changes nothing."
                        : " Its clock plot's line is poor; Tools > Best Clock Root puts the root where that line fits best." ) );
        return phy;
    }

    /** One node of {@link #rootToTipTree}: a clade at its (unwritten) date, or a tip at its date and offset; the
     *  branch length is the divergence gained from the parent's. */
    private static PhylogenyNode rootToTipNode( final Object[] spec, final double parent_div, final double root_date,
                                                final double rate, final boolean undated_tip ) {
        final PhylogenyNode n = new PhylogenyNode();
        n.setName( (String) spec[ 0 ] );
        final double date = (Double) spec[ 1 ];
        if ( spec[ 2 ] instanceof Object[][] ) {
            final double div = ( date - root_date ) * rate;
            n.setDistanceToParent( Double.parseDouble( plain( div - parent_div ) ) );
            for( final Object[] m : (Object[][]) spec[ 2 ] ) {
                n.addAsChild( rootToTipNode( m, div, root_date, rate, undated_tip ) );
            }
        }
        else {
            final double div = ( ( date - root_date ) * rate ) + ( ( (Integer) spec[ 2 ] ) * 4e-4 );
            n.setDistanceToParent( Double.parseDouble( plain( div - parent_div ) ) );
            if ( !( undated_tip && "S-3".equals( n.getName() ) ) ) {
                n.getNodeData().setDate( new org.forester.phylogeny.data.Date( "", new java.math.BigDecimal( plain( date ) ),
                                                                                null, null, "year" ) );
            }
        }
        return n;
    }

    private static void appendMember( final StringBuilder sb, final String member ) {
        if ( sb.length() > 0 ) {
            sb.append( ',' );
        }
        sb.append( member );
    }

    private static String clockPlotNode( final String name, final double date, final double parent_date,
                                         final String region, final double div ) {
        return ( ( name == null ) ? "" : name ) + "[&num_date=" + plain( date ) + ",region=" + region + ",div="
                + plain( div ) + "]:" + plain( date - parent_date );
    }

    private static String auspiceTip( final String[] t, final double parent_date, final double root, final double clock,
                                      final String clade ) {
        final double date = Double.parseDouble( t[ 1 ] );
        return t[ 0 ] + "[&num_date=" + t[ 1 ] + ",num_date_CI=" + t[ 4 ] + ",clade=" + clade + ",region=" + t[ 3 ]
                + ",country=" + t[ 2 ] + ",div=" + plain( ( date - root ) * clock ) + "]:" + plain( date - parent_date );
    }

    private static String auspiceInternal( final String name, final double date, final double parent_date, final double root,
                                           final double clock, final String ci, final String region ) {
        return name + "[&num_date=" + plain( date ) + ",num_date_CI=" + ci + ",region=" + region + ",div="
                + plain( ( date - root ) * clock ) + "]:" + plain( date - parent_date );
    }

    /** TreeTime's CLI Nexus: a Taxa block, the blob AFTER the length, mutations quoted, date to two decimals. It
     *  writes the SAME date= on timetree.nexus (lengths in years) and on divergence_tree.nexus (substitutions) --
     *  which is why a date= becomes a date value only where the tree confirms it. The pair is the demo AND the
     *  regression fixture of that rule. */
    private static String treeTimeNexus( final boolean time_tree ) {
        final double f = time_tree ? 1.0 : 0.003; // years, or substitutions per site
        final String[] names = { "A/Accra/11/2014", "A/Abidjan/3/2015", "A/Dakar/8/2016", "A/Nairobi/5/2013", "A/Kinshasa/2/2015",
                "A/Kigali/9/2016" };
        return "#NEXUS\nBegin Taxa;\n Dimensions NTax=" + names.length + ";\n TaxLabels " + String.join( " ", names )
                + "\nEnd;\nBegin Trees;\n Tree tree1=((" + names[ 0 ] + ":" + tt( 2.25, f ) + "[&mutations=\"A112G,T530C\",date=2014.25],("
                + names[ 1 ] + ":" + tt( 2.5, f ) + "[&mutations=\"G71A\",date=2015.60]," + names[ 2 ] + ":" + tt( 3.2, f )
                + "[&mutations=\"C404T,A871G,T902C\",date=2016.30])NODE_0000002:" + tt( 1.1, f ) + "[&mutations=\"T233C\",date=2013.10])NODE_0000001:"
                + tt( 2.0, f ) + "[&mutations=\"A45G,C610T\",date=2012.00],(" + names[ 3 ] + ":" + tt( 2.25, f ) + "[&mutations=\"G319A\",date=2013.75],("
                + names[ 4 ] + ":" + tt( 2.25, f ) + "[&date=2015.05]," + names[ 5 ] + ":" + tt( 4.1, f )
                + "[&mutations=\"T18C,G777A\",date=2016.90])NODE_0000004:" + tt( 1.3, f ) + "[&mutations=\"C502T\",date=2012.80])NODE_0000003:"
                + tt( 1.5, f ) + "[&mutations=\"A690G\",date=2011.50])NODE_0000000:" + tt( 0.1, f ) + "[&date=2010.00];\nEnd;\n";
    }

    private static String tt( final double years, final double factor ) {
        return String.format( java.util.Locale.ROOT, "%.8f", years * factor ).replaceAll( "0+$", "" ).replaceAll( "\\.$", ".0" );
    }

    /** TreeTime's Newick: an internal node's NAME glued to its "%1.2f" confidence (NODE_00000010.98 is node
     *  NODE_0000001 with confidence 0.98); a node without a confidence keeps its clean name. */
    private static String treeTimeNewick() {
        return "((A/Accra/11/2014:0.00675,(A/Abidjan/3/2015:0.0075,A/Dakar/8/2016:0.0096)NODE_00000021.00:0.0033)NODE_00000010.98:0.006,"
                + "(A/Nairobi/5/2013:0.00675,(A/Kinshasa/2/2015:0.00675,A/Kigali/9/2016:0.0123)NODE_00000040.81:0.0039)NODE_0000003:0.0045)"
                + "NODE_0000000:0.0003;\n";
    }

    /** MrBayes 3.2 "sumt" consensus (.con.tre), conformat=figtree: [&U], a TRANSLATE table, TWO blobs per node with
     *  the branch length BETWEEN them, prob(percent) and prob+-sd quoted, a basal trichotomy. */
    private static String mrBayesConsensus() {
        final String[] taxa = { "Homo_sapiens", "Pan_troglodytes", "Gorilla_gorilla", "Pongo_abelii", "Hylobates_lar" };
        final StringBuilder sb = new StringBuilder( "#NEXUS\n[ID: 4719253806]\nbegin taxa;\n\tdimensions ntax=" + taxa.length
                + ";\n\ttaxlabels\n" );
        for( final String t : taxa ) {
            sb.append( "\t\t" ).append( t ).append( '\n' );
        }
        sb.append( "\t\t;\nend;\nbegin trees;\n\ttranslate\n" );
        for( int i = 0; i < taxa.length; ++i ) {
            sb.append( "\t\t" ).append( i + 1 ).append( '\t' ).append( taxa[ i ] ).append( ( i < ( taxa.length - 1 ) ) ? ",\n" : "\n\t\t;\n" );
        }
        sb.append( "   tree con_50_majrule = [&U] (" ).append( mb( "5", 1.0, 0.0, 0.0521 ) ).append( ',' ).append( mb( "4", 1.0, 0.0, 0.0342 ) )
                .append( ",(" ).append( mb( "3", 1.0, 0.0, 0.0178 ) ).append( ",(" ).append( mb( "1", 1.0, 0.0, 0.0064 ) ).append( ',' )
                .append( mb( "2", 1.0, 0.0, 0.0071 ) ).append( ')' ).append( mb( "", 0.87, 0.021, 0.0042 ) ).append( ')' )
                .append( mb( "", 1.0, 0.0, 0.0153 ) ).append( ");\nend;\n" );
        return sb.toString();
    }

    private static String mb( final String label, final double prob, final double sd, final double length ) {
        final int pct = ( int ) Math.round( prob * 100 );
        final int sd_pct = ( int ) Math.round( sd * 100 );
        return label + "[&prob=" + sci( prob ) + ",prob_stddev=" + sci( sd ) + ",prob_range={" + sci( Math.max( 0, prob - ( 2 * sd ) ) ) + ","
                + sci( Math.min( 1, prob + ( 2 * sd ) ) ) + "},prob(percent)=\"" + pct + "\",prob+-sd=\"" + pct + "+-" + sd_pct + "\"]:" + sci( length )
                + "[&length_mean=" + sci( length * 1.006 ) + ",length_median=" + sci( length ) + ",length_95%HPD={" + sci( length * 0.78 ) + ","
                + sci( length * 1.22 ) + "}]";
    }

    private static String sci( final double d ) {
        return String.format( java.util.Locale.ROOT, "%.8e", d );
    }

    private static String plain( final double d ) {
        return new java.math.BigDecimal( d ).setScale( 6, java.math.RoundingMode.HALF_UP ).stripTrailingZeros().toPlainString();
    }

    /** Write a companion plain-text data file (e.g. a CSV to import onto a demo tree). */
    private static void writeText( final File dir, final String file_name, final String content ) throws IOException {
        java.nio.file.Files.writeString( new File( dir, file_name ).toPath(), content );
        if ( !_quiet ) {
            System.out.println( "  " + file_name + " (" + content.lines().count() + " lines)" );
        }
    }

    // ----- "Import annotations": a plain-named tip tree with NO per-tip data, paired with a companion CSV to
    //       import onto it (File > Import Annotations). Demonstrates the CSV/TSV keyed join.
    private static Phylogeny importAnnotationsTree() {
        final PhylogenyNode root = clade( 0.0,
                clade( 0.05, leaf( "isolate_01" ), leaf( "isolate_02" ), leaf( "isolate_03" ) ),
                clade( 0.06, leaf( "isolate_04" ), leaf( "isolate_05" ), leaf( "isolate_06" ) ),
                clade( 0.05, leaf( "isolate_07" ), leaf( "isolate_08" ),
                       clade( 0.03, leaf( "isolate_09" ), leaf( "isolate_10" ) ) ),
                clade( 0.06, leaf( "isolate_11" ), leaf( "isolate_12" ) ) );
        return tree( root, "Import metadata (demo)",
                     "A plain 12-tip tree (isolate_01..isolate_12) carrying NO per-tip data. Pair it with the "
                             + "companion import-annotations.csv: File > Import Metadata, pick the CSV, match the "
                             + "\"name\" column against the tip name; the host/country/reads columns are joined onto "
                             + "the tips -- then Color by host, or show reads as a metadata column." );
    }

    /** The companion table for {@link #importAnnotationsTree()}: a categorical 'host', a quoted 'country' (with an
     *  embedded comma, for CSV realism), a numeric 'reads', and a binary 'resistant' (yes / no, with two blanks =
     *  untested -- so it renders as a filled / hollow / nothing Symbol column after import). 'resistant' is the LAST
     *  column so 'reads' stays column index 3 (the import tool test renames that column by index). */
    private static String importAnnotationsCsv() {
        return "name,host,country,reads,resistant\n"
                + "isolate_01,mosquito,USA,1200,yes\n"
                + "isolate_02,mosquito,USA,980,no\n"
                + "isolate_03,bat,China,1543,yes\n"
                + "isolate_04,bat,China,760,\n"
                + "isolate_05,pig,Vietnam,410,no\n"
                + "isolate_06,pig,Vietnam,1330,yes\n"
                + "isolate_07,bird,\"Congo, DR\",275,no\n"
                + "isolate_08,bird,Kenya,1890,yes\n"
                + "isolate_09,mosquito,Brazil,640,\n"
                + "isolate_10,mosquito,Brazil,1120,yes\n"
                + "isolate_11,pig,Vietnam,505,no\n"
                + "isolate_12,bat,China,1450,yes\n";
    }

    // ----- "Pangenome presence/absence": a REALISTIC stress case for the heat-map MATRIX -- 100 strains x 40 genes,
    //       as a plain tree plus the annotation table a lab actually has. Each cell is an ORDINAL certainty 0..4
    //       (evidence strength that the gene is present: 0 definitely absent .. 4 definitely present); a BLANK cell
    //       is NOT ASSESSED, which is not the same as 0.
    //
    //       Built to teach something rather than to look plausible. A random matrix looks fine in a heat map and
    //       tests nothing, so gene presence is simulated by GAIN/LOSS ON THE TREE and the 0..4 value is EMITTED from
    //       that hidden presence. The 40 genes are deliberately heterogeneous because each class stresses a matrix
    //       differently: core (everywhere), clade-specific (gained on one internal branch, so a real block), patchy
    //       (HGT-like, little signal), rare (two or three strains) and ambiguous (a real pattern behind weak evidence,
    //       so mostly mid-scale). About 4% of cells are unassessed, plus one draft genome missing most of its genes.
    //
    //       The table lists the genes GROUPED BY CLASS, not alphabetically: View > Clustergram lays the matrix out in
    //       the table's own column order, so the classes read as horizontal bands. (The columns used to come out by
    //       visualization score, which scattered the classes -- this demo is the case that exposed it.)
    //
    //       Deterministic: java.util.Random's algorithm is specified, and every draw walks a LIST, never a hash set --
    //       the Python prototype of this generator drew a random number per element of a set and so produced
    //       different data on every run. NOT the same bytes as the joint contract fixture in
    //       test_data/pangenome_contract, which is pinned separately and must never be regenerated from this.
    private static final long       PANGENOME_SEED     = 20260917L;
    private static final int[]      PANGENOME_CLADES   = { 28, 22, 18, 14, 11, 7 }; // = 100 strains
    private static final String[]   PANGENOME_GENERA   = { "Klebsiella", "Escherichia", "Enterobacter", "Citrobacter",
            "Salmonella", "Serratia" };
    private static final String[]   PANGENOME_SPECIES  = { "pneumoniae", "coli", "cloacae", "freundii", "enterica",
            "marcescens" };
    private static final String[]   PANGENOME_CORE     = { "rpoB", "gyrA", "dnaK", "recA", "groEL", "ftsZ", "atpD",
            "infB" };
    private static final String[]   PANGENOME_CLADE    = { "blaTEM", "blaCTX-M", "tetM", "vanA", "mecA", "aac6-Ib",
            "sul1", "qnrS", "mcr-1", "ermB", "catA1", "dfrA17", "strA", "aadA1", "oqxAB" };
    private static final String[]   PANGENOME_PATCHY   = { "intI1", "tnpA", "IS26", "traJ", "repA", "mobA", "virB4",
            "tra8" };
    private static final String[]   PANGENOME_RARE     = { "cbaABC", "pks_island", "clbB", "ybtS", "iroN" };
    private static final String[]   PANGENOME_AMBIG    = { "hyp_0417", "hyp_1132", "divergent_ompK", "pseudo_fimH" };
    /** Emission, P(certainty | hidden presence): rows are {value, probability}, each table summing to 1. */
    private static final double[][] EMIT_PRESENT       = { { 4, 0.70 }, { 3, 0.20 }, { 2, 0.08 }, { 1, 0.02 } };
    private static final double[][] EMIT_ABSENT        = { { 0, 0.75 }, { 1, 0.18 }, { 2, 0.06 }, { 3, 0.01 } };
    /** The ambiguous genes: a real presence pattern seen through WEAK evidence, so they pile up mid-scale. */
    private static final double[][] EMIT_PRESENT_WEAK  = { { 4, 0.10 }, { 3, 0.33 }, { 2, 0.42 }, { 1, 0.15 } };
    private static final double[][] EMIT_ABSENT_WEAK   = { { 0, 0.30 }, { 1, 0.32 }, { 2, 0.30 }, { 3, 0.08 } };

    /** The tree and its table come from ONE simulation, so they are built together and written separately. */
    private static final class TreeAndTable {

        final Phylogeny _tree;
        final String    _tsv;

        TreeAndTable( final Phylogeny tree, final String tsv ) {
            _tree = tree;
            _tsv = tsv;
        }
    }

    private static TreeAndTable pangenome() {
        final Random rnd = new Random( PANGENOME_SEED );
        final List<String> names = pangenomeStrainNames();
        final PhylogenyNode root = new PhylogenyNode();
        int at = 0;
        for( final int size : PANGENOME_CLADES ) {
            final PhylogenyNode clade = yuleClade( names.subList( at, at + size ), rnd );
            clade.setDistanceToParent( round6( uniform( rnd, 0.08, 0.16 ) ) ); // deep, well-separated stems
            root.addAsChild( clade );
            at += size;
        }
        final Phylogeny phy = tree( root, "Pangenome presence/absence (demo)",
                                    "100 synthetic strains in six species-level clades, carrying NO per-tip data. "
                                            + "Pair it with the companion pangenome-presence-absence.tsv: 40 genes, "
                                            + "each cell an ordinal certainty 0..4 that the gene is present (0 "
                                            + "definitely absent .. 4 definitely present), a blank cell NOT "
                                            + "ASSESSED. File > Import Metadata, match the \"strain\" column "
                                            + "against the tip name, then View > Clustergram." );
        final List<PhylogenyNode> tips = phy.getExternalNodes();
        final int n = tips.size();
        final Map<String, Integer> tip_index = new HashMap<String, Integer>(); // lookups only, never iterated
        for( int t = 0; t < n; ++t ) {
            tip_index.put( tips.get( t ).getName(), t );
        }
        final List<PhylogenyNode> internals = new ArrayList<PhylogenyNode>();
        for( final PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode node = it.next();
            if ( !node.isExternal() ) {
                internals.add( node );
            }
        }
        // the HIDDEN truth, one row per gene, in the table's column order (grouped by class)
        final List<String> genes = new ArrayList<String>();
        final List<boolean[]> truth = new ArrayList<boolean[]>();
        final List<Boolean> weak = new ArrayList<Boolean>();
        for( final String g : PANGENOME_CORE ) { // everywhere, with the occasional real loss
            final boolean[] p = new boolean[ n ];
            for( int t = 0; t < n; ++t ) {
                p[ t ] = rnd.nextDouble() >= 0.01;
            }
            genes.add( g );
            truth.add( p );
            weak.add( false );
        }
        for( final String g : PANGENOME_CLADE ) { // gained once on an internal branch, then lost here and there
            final boolean[] p = new boolean[ n ];
            for( final int t : tipIndices( pickClade( internals, 4, 45, rnd ), tip_index ) ) {
                p[ t ] = rnd.nextDouble() >= 0.08;
            }
            for( int t = 0; t < n; ++t ) { // rare HGT out of the clade: a stray carrier worth drawing, kept LOW
                if ( !p[ t ] && ( rnd.nextDouble() < 0.004 ) ) {
                    p[ t ] = true;
                }
            }
            genes.add( g );
            truth.add( p );
            weak.add( false );
        }
        for( final String g : PANGENOME_PATCHY ) { // HGT-like: high gain/loss, little phylogenetic signal
            final double rate = uniform( rnd, 0.15, 0.45 );
            final boolean[] p = new boolean[ n ];
            for( int t = 0; t < n; ++t ) {
                p[ t ] = rnd.nextDouble() < rate;
            }
            genes.add( g );
            truth.add( p );
            weak.add( false );
        }
        for( final String g : PANGENOME_RARE ) { // a recent gain in two or three strains
            final boolean[] p = new boolean[ n ];
            final PhylogenyNode small = pickClade( internals, 2, 3, rnd );
            if ( small != null ) {
                for( final int t : tipIndices( small, tip_index ) ) {
                    p[ t ] = true;
                }
            }
            else {
                p[ rnd.nextInt( n ) ] = true;
            }
            genes.add( g );
            truth.add( p );
            weak.add( false );
        }
        for( final String g : PANGENOME_AMBIG ) { // a real clade pattern, but the evidence for it is WEAK
            final boolean[] p = new boolean[ n ];
            for( final int t : tipIndices( pickClade( internals, 8, 45, rnd ), tip_index ) ) {
                p[ t ] = true;
            }
            genes.add( g );
            truth.add( p );
            weak.add( true );
        }
        // emit the OBSERVED certainty from the hidden truth; a blank cell is "not assessed", never a 0
        final int draft = rnd.nextInt( n ); // one draft genome: most of its genes unassessed
        // The draft's blanks are placed BY CONSTRUCTION -- exactly 60% of its cells -- not drawn at p = 0.60 per
        // cell: drawn, this seed left it only 14 of 40 blank (a 1-in-800 outcome), and the promise above that it is
        // "missing most of its genes" would have been false. A feature the README promises must hold by design,
        // not by the luck of a seed.
        final List<Integer> draft_order = new ArrayList<Integer>();
        for( int g = 0; g < genes.size(); ++g ) {
            draft_order.add( g );
        }
        Collections.shuffle( draft_order, rnd );
        final boolean[] draft_blank = new boolean[ genes.size() ];
        for( int k = 0; k < Math.round( 0.60 * genes.size() ); ++k ) {
            draft_blank[ draft_order.get( k ) ] = true;
        }
        final StringBuilder sb = new StringBuilder( "strain" );
        for( final String g : genes ) {
            sb.append( '\t' ).append( g );
        }
        sb.append( '\n' );
        for( int t = 0; t < n; ++t ) {
            sb.append( tips.get( t ).getName() );
            for( int g = 0; g < genes.size(); ++g ) {
                final boolean present = truth.get( g )[ t ];
                final double[][] emit = weak.get( g ) ? ( present ? EMIT_PRESENT_WEAK : EMIT_ABSENT_WEAK )
                        : ( present ? EMIT_PRESENT : EMIT_ABSENT );
                final int value = draw( emit, rnd );
                // both draws are ALWAYS made, so the random stream does not depend on which cells go missing
                final double r = rnd.nextDouble();
                final boolean missing = ( t == draft ) ? draft_blank[ g ] : ( r < 0.04 );
                sb.append( '\t' );
                if ( !missing ) {
                    sb.append( value );
                }
            }
            sb.append( '\n' );
        }
        return new TreeAndTable( phy, sb.toString() );
    }

    /** Readable, deliberately VARIED-LENGTH strain names (8..21 chars) -- the label column is part of the test. */
    private static List<String> pangenomeStrainNames() {
        final List<String> names = new ArrayList<String>();
        for( int c = 0; c < PANGENOME_CLADES.length; ++c ) {
            final String genus = PANGENOME_GENERA[ c ];
            final String sp = PANGENOME_SPECIES[ c ];
            final String abbrev = genus.charAt( 0 ) + sp.substring( 0, 3 );
            for( int i = 0; i < PANGENOME_CLADES[ c ]; ++i ) {
                switch ( i % 3 ) {
                    case 0:
                        names.add( String.format( Locale.ROOT, "%s_ST%d_%02d", abbrev, 11 + ( 37 * c ), i + 1 ) );
                        break;
                    case 1:
                        names.add( String.format( Locale.ROOT, "%s_%s_isolate_%03d", genus.substring( 0, 4 ),
                                                  sp.substring( 0, 4 ), ( 100 * c ) + i + 1 ) );
                        break;
                    default:
                        names.add( String.format( Locale.ROOT, "%s_%c%02d", abbrev, ( char ) ( 'A' + c ), i + 1 ) );
                }
            }
        }
        return names;
    }

    // ----- "Sparse accessory genome": the matrix that makes the two CLUSTERED column orders disagree -- 50 strains
    //       x 18 genes, the same ordinal certainty 0..4 as the pangenome demo, a blank cell NOT ASSESSED.
    //
    //       The pangenome demo is realistic, and so it does NOT isolate the double-zero problem: every one of its 780
    //       gene pairs co-occurs in some strain (measured), so Euclidean distance never picks a neighbour the two
    //       genes are never present together in. This one is built so that it must. Each of the six lineages carries
    //       its own capsule locus (clade-wide) and its own PROPHAGE, present in just two strains of that lineage; two
    //       ORPHAN genes sit in one strain each. So the eight rare columns are nearly all zeros, and no two of them
    //       share a single strain.
    //
    //       Euclidean distance reads those shared zeros as agreement, so the rare columns are each other's nearest
    //       neighbours and clump into one meaningless block. Bray-Curtis drops a strain where both columns are 0, so
    //       the same rare columns are maximally distant from each other (1.0 -- never present together) and each one
    //       lands beside the capsule locus of the lineage it actually lives in. View > Order Matrix Columns switches
    //       between the two readings of the same data.
    //
    //       Built BY CONSTRUCTION, not by the luck of a seed: presence is placed deterministically and only cells
    //       whose hidden truth is ABSENT may go unassessed, so a rare gene can never lose the two cells that carry
    //       it. The noise is in the CERTAINTY, drawn from the emission tables -- and absence is SHARP here (0.92 of
    //       an absent cell is a plain 0), because it is the exact zeros that Bray-Curtis drops: on a matrix whose
    //       absences are recorded as 1s and 2s the double zero is not double and neither distance can help.
    private static final long       SPARSE_SEED     = 20260919L;
    private static final int[]      SPARSE_CLADES   = { 10, 9, 9, 8, 7, 7 }; // = 50 strains
    private static final String[]   SPARSE_ABBREV   = { "Kpn", "Eco", "Ecl", "Cfr", "Sen", "Sma" };
    private static final String[]   SPARSE_CORE     = { "rpoB", "gyrA", "recA", "dnaK" };
    /** One per lineage, carried by the whole lineage. */
    private static final String[]   SPARSE_CAPSULE  = { "cps_K1", "cps_K2", "cps_K5", "cps_K20", "cps_K54", "cps_K64" };
    /** One per lineage, in TWO of its strains -- and so in no strain any other prophage is in. */
    private static final String[]   SPARSE_PROPHAGE = { "prophage_Mu", "prophage_P2", "prophage_lambda",
            "prophage_HK97", "prophage_Sf6", "prophage_T1" };
    /** One strain each, in different lineages: the extreme case, two columns with a single 4 in 50 cells. */
    private static final String[]   SPARSE_ORPHAN   = { "orf_hypo_1", "orf_hypo_2" };
    /** Absence is a plain 0 far more often than in the pangenome demo -- see the note above. */
    private static final double[][] EMIT_ABSENT_SHARP = { { 0, 0.92 }, { 1, 0.07 }, { 2, 0.01 } };

    private static TreeAndTable sparseAccessoryGenome() {
        final Random rnd = new Random( SPARSE_SEED );
        final List<String> names = new ArrayList<String>();
        for( int c = 0; c < SPARSE_CLADES.length; ++c ) {
            for( int i = 0; i < SPARSE_CLADES[ c ]; ++i ) {
                names.add( String.format( Locale.ROOT, "%s_L%d_%02d", SPARSE_ABBREV[ c ], c + 1, i + 1 ) );
            }
        }
        final PhylogenyNode root = new PhylogenyNode();
        int at = 0;
        for( final int size : SPARSE_CLADES ) {
            final PhylogenyNode clade = yuleClade( names.subList( at, at + size ), rnd );
            clade.setDistanceToParent( round6( uniform( rnd, 0.08, 0.16 ) ) );
            root.addAsChild( clade );
            at += size;
        }
        final Phylogeny phy = tree( root, "Sparse accessory genome (demo)",
                                    "50 synthetic strains in six lineages, carrying NO per-tip data. Pair it with "
                                            + "the companion sparse-accessory-genome.tsv: 18 genes, each cell an "
                                            + "ordinal certainty 0..4 that the gene is present, a blank cell NOT "
                                            + "ASSESSED. File > Import Metadata, match the \"strain\" column "
                                            + "against the tip name, then View > Clustergram -- and compare the two "
                                            + "clustered orders in View > Order Matrix Columns: the eight rare genes "
                                            + "clump together under \"Clustered (co-occurrence)\", which counts the "
                                            + "strains they are jointly ABSENT from as agreement, and move beside "
                                            + "the lineage they actually live in under \"Clustered (ignoring shared "
                                            + "absence)\"." );
        final List<PhylogenyNode> tips = phy.getExternalNodes();
        final int n = tips.size();
        final Map<String, Integer> tip_index = new HashMap<String, Integer>(); // lookups only, never iterated
        for( int t = 0; t < n; ++t ) {
            tip_index.put( tips.get( t ).getName(), t );
        }
        // the HIDDEN truth, one row per gene, in the table's column order (grouped by class)
        final List<String> genes = new ArrayList<String>();
        final List<boolean[]> truth = new ArrayList<boolean[]>();
        for( final String g : SPARSE_CORE ) { // every strain
            final boolean[] p = new boolean[ n ];
            Arrays.fill( p, true );
            genes.add( g );
            truth.add( p );
        }
        int start = 0;
        final int[] clade_start = new int[ SPARSE_CLADES.length ];
        for( int c = 0; c < SPARSE_CLADES.length; ++c ) {
            clade_start[ c ] = start;
            start += SPARSE_CLADES[ c ];
        }
        for( int c = 0; c < SPARSE_CAPSULE.length; ++c ) { // the whole lineage
            final boolean[] p = new boolean[ n ];
            for( int i = 0; i < SPARSE_CLADES[ c ]; ++i ) {
                p[ tip_index.get( names.get( clade_start[ c ] + i ) ) ] = true;
            }
            genes.add( SPARSE_CAPSULE[ c ] );
            truth.add( p );
        }
        for( int c = 0; c < SPARSE_PROPHAGE.length; ++c ) { // two strains of that lineage, and no other
            final boolean[] p = new boolean[ n ];
            for( int i = 0; i < 2; ++i ) {
                p[ tip_index.get( names.get( clade_start[ c ] + i ) ) ] = true;
            }
            genes.add( SPARSE_PROPHAGE[ c ] );
            truth.add( p );
        }
        for( int k = 0; k < SPARSE_ORPHAN.length; ++k ) { // one strain each, in the first and the last lineage
            final boolean[] p = new boolean[ n ];
            final int clade = ( k == 0 ) ? 0 : ( SPARSE_CLADES.length - 1 );
            p[ tip_index.get( names.get( ( clade_start[ clade ] + SPARSE_CLADES[ clade ] ) - 1 ) ) ] = true;
            genes.add( SPARSE_ORPHAN[ k ] );
            truth.add( p );
        }
        final StringBuilder sb = new StringBuilder( "strain" );
        for( final String g : genes ) {
            sb.append( '\t' ).append( g );
        }
        sb.append( '\n' );
        for( int t = 0; t < n; ++t ) {
            sb.append( tips.get( t ).getName() );
            for( int g = 0; g < genes.size(); ++g ) {
                final boolean present = truth.get( g )[ t ];
                final int value = draw( present ? EMIT_PRESENT : EMIT_ABSENT_SHARP, rnd );
                // both draws are ALWAYS made, so the random stream does not depend on which cells go missing
                final double r = rnd.nextDouble();
                sb.append( '\t' );
                if ( present || ( r >= 0.03 ) ) { // only an ABSENT cell may be unassessed -- see the note above
                    sb.append( value );
                }
            }
            sb.append( '\n' );
        }
        return new TreeAndTable( phy, sb.toString() );
    }

    /** Grows a clade by repeatedly splitting a randomly chosen lineage (a Yule process), then names the tips. */
    private static PhylogenyNode yuleClade( final List<String> tip_names, final Random rnd ) {
        final PhylogenyNode clade_root = new PhylogenyNode();
        final List<PhylogenyNode> lineages = new ArrayList<PhylogenyNode>();
        lineages.add( clade_root );
        while ( lineages.size() < tip_names.size() ) {
            final PhylogenyNode parent = lineages.remove( rnd.nextInt( lineages.size() ) );
            for( int k = 0; k < 2; ++k ) {
                final PhylogenyNode child = new PhylogenyNode();
                child.setDistanceToParent( round6( uniform( rnd, 0.003, 0.020 ) ) );
                parent.addAsChild( child );
                lineages.add( child );
            }
        }
        Collections.shuffle( lineages, rnd ); // specified algorithm: deterministic for a given Random
        for( int i = 0; i < lineages.size(); ++i ) {
            lineages.get( i ).setName( tip_names.get( i ) );
            lineages.get( i ).setDistanceToParent( round6( uniform( rnd, 0.004, 0.030 ) ) );
        }
        return clade_root;
    }

    /** A random internal node whose clade has {@code lo..hi} tips, or null if there is none. */
    private static PhylogenyNode pickClade( final List<PhylogenyNode> internals, final int lo, final int hi,
                                           final Random rnd ) {
        final List<PhylogenyNode> candidates = new ArrayList<PhylogenyNode>();
        for( final PhylogenyNode node : internals ) {
            final int size = node.getAllExternalDescendants().size();
            if ( ( size >= lo ) && ( size <= hi ) ) {
                candidates.add( node );
            }
        }
        return candidates.isEmpty() ? null : candidates.get( rnd.nextInt( candidates.size() ) );
    }

    private static List<Integer> tipIndices( final PhylogenyNode clade, final Map<String, Integer> tip_index ) {
        final List<Integer> out = new ArrayList<Integer>();
        if ( clade != null ) {
            for( final PhylogenyNode tip : clade.getAllExternalDescendants() ) {
                out.add( tip_index.get( tip.getName() ) );
            }
        }
        return out;
    }

    private static int draw( final double[][] table, final Random rnd ) {
        final double r = rnd.nextDouble();
        double acc = 0.0;
        for( final double[] row : table ) {
            acc += row[ 1 ];
            if ( r < acc ) {
                return ( int ) row[ 0 ];
            }
        }
        return ( int ) table[ table.length - 1 ][ 0 ];
    }

    private static double uniform( final Random rnd, final double lo, final double hi ) {
        return lo + ( rnd.nextDouble() * ( hi - lo ) );
    }

    private static double round6( final double d ) {
        return Math.round( d * 1.0e6 ) / 1.0e6;
    }

    // ----- "Import GTDB Taxonomy": a tree of Bacteria + Archaea genomes named ONLY by their assembly accession
    //       (no taxonomy), paired with a GTDB-Tk-style classification table (user_genome -> d__..;p__..;s__..).
    //       File > Import GTDB Taxonomy, pick gtdb-classifications.tsv -> each rank becomes a gtdb:<rank> property
    //       (+ a taxonomy at the most specific rank) -> Color by gtdb:phylum / gtdb:domain, or add an Annotation
    //       Column for gtdb:family. Entirely offline.
    private static Phylogeny gtdbGenomeTree() {
        // Bacteria
        final PhylogenyNode pseudomonadota = clade( 0.06, clade( 0.03, leaf( "GCF_000005845.2" ), // E. coli
                                                                  leaf( "GCF_000006945.2" ) ),      // Salmonella enterica
                                                    leaf( "GCF_000006765.1" ) );                    // Pseudomonas aeruginosa
        final PhylogenyNode bacillota = clade( 0.06, clade( 0.03, leaf( "GCF_000009045.1" ),        // Bacillus subtilis
                                                            leaf( "GCF_000013425.1" ) ),            // Staphylococcus aureus
                                               leaf( "GCF_000009065.1" ) );                          // Clostridioides difficile
        final PhylogenyNode actino_bactero_cyano = clade( 0.05,
                                                          clade( 0.04, leaf( "GCF_000195955.2" ),    // Mycobacterium tuberculosis
                                                                 leaf( "GCF_000203835.1" ) ),       // Streptomyces coelicolor
                                                          clade( 0.05, leaf( "GCF_000025985.1" ),    // Bacteroides fragilis
                                                                 leaf( "GCF_000011465.1" ) ) );      // Prochlorococcus marinus
        final PhylogenyNode bacteria = clade( 0.08, pseudomonadota,
                                              clade( 0.05, bacillota, actino_bactero_cyano ) );
        // Archaea
        final PhylogenyNode archaea = clade( 0.09, leaf( "GCF_000091665.1" ),                        // Methanocaldococcus jannaschii
                                             clade( 0.05, leaf( "GCF_000006805.1" ),                 // Halobacterium salinarum
                                                    clade( 0.05, leaf( "GCF_000018465.1" ),          // Nitrosopumilus maritimus
                                                           leaf( "GCF_000007765.1" ) ) ) );          // Saccharolobus solfataricus
        final PhylogenyNode root = clade( 0.0, bacteria, archaea );
        return tree( root, "Import GTDB Taxonomy (demo)",
                     "A tree of 14 Bacteria + Archaea genomes named only by their assembly accession -- no taxonomy. "
                             + "Pair it with the companion gtdb-classifications.tsv (a GTDB-Tk-style table): "
                             + "File > Import GTDB Taxonomy, pick the TSV. Each GTDB rank becomes a gtdb:<rank> "
                             + "metadata field (+ a taxonomy at the most specific rank), so you can Color by gtdb:phylum "
                             + "or gtdb:domain, add a Metadata Column for gtdb:family, and search gtdb:genus -- "
                             + "entirely offline." );
    }

    /** The companion GTDB-Tk-style classification table for {@link #gtdbGenomeTree()}: two columns
     *  (user_genome &lt;TAB&gt; classification), one genome per row, the classification a 7-rank d__..;p__..;s__.. string. */
    private static String gtdbClassificationsTsv() {
        return "user_genome\tclassification\n"
                + "GCF_000005845.2\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli\n"
                + "GCF_000006945.2\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Salmonella;s__Salmonella enterica\n"
                + "GCF_000006765.1\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Pseudomonadales;f__Pseudomonadaceae;g__Pseudomonas;s__Pseudomonas aeruginosa\n"
                + "GCF_000009045.1\td__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__Bacillus subtilis\n"
                + "GCF_000013425.1\td__Bacteria;p__Bacillota;c__Bacilli;o__Staphylococcales;f__Staphylococcaceae;g__Staphylococcus;s__Staphylococcus aureus\n"
                + "GCF_000009065.1\td__Bacteria;p__Bacillota_A;c__Clostridia;o__Peptostreptococcales;f__Peptostreptococcaceae;g__Clostridioides;s__Clostridioides difficile\n"
                + "GCF_000195955.2\td__Bacteria;p__Actinomycetota;c__Actinomycetia;o__Mycobacteriales;f__Mycobacteriaceae;g__Mycobacterium;s__Mycobacterium tuberculosis\n"
                + "GCF_000203835.1\td__Bacteria;p__Actinomycetota;c__Actinomycetia;o__Streptomycetales;f__Streptomycetaceae;g__Streptomyces;s__Streptomyces coelicolor\n"
                + "GCF_000025985.1\td__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Bacteroidales;f__Bacteroidaceae;g__Bacteroides;s__Bacteroides fragilis\n"
                + "GCF_000011465.1\td__Bacteria;p__Cyanobacteriota;c__Cyanobacteriia;o__PCC-6307;f__Cyanobiaceae;g__Prochlorococcus;s__Prochlorococcus marinus\n"
                + "GCF_000091665.1\td__Archaea;p__Methanobacteriota;c__Methanococci;o__Methanococcales;f__Methanocaldococcaceae;g__Methanocaldococcus;s__Methanocaldococcus jannaschii\n"
                + "GCF_000006805.1\td__Archaea;p__Halobacteriota;c__Halobacteria;o__Halobacteriales;f__Halobacteriaceae;g__Halobacterium;s__Halobacterium salinarum\n"
                + "GCF_000018465.1\td__Archaea;p__Thermoproteota;c__Nitrososphaeria;o__Nitrosopumilales;f__Nitrosopumilaceae;g__Nitrosopumilus;s__Nitrosopumilus maritimus\n"
                + "GCF_000007765.1\td__Archaea;p__Thermoproteota;c__Thermoprotei;o__Sulfolobales;f__Sulfolobaceae;g__Saccharolobus;s__Saccharolobus solfataricus\n";
    }

    // ----- "Size by property": one numeric property (sequencing read count) spanning ~3 orders of magnitude, so the
    //       area-proportional tip dots vary strongly. Load -> "Size by: read_count".
    private static Phylogeny sizeByPropertyTree() {
        final PhylogenyNode a = sizedLeaf( "A/HongKong/1997", 120 );
        final PhylogenyNode b = sizedLeaf( "A/goose/Guangdong/1996", 5200 );
        final PhylogenyNode c = sizedLeaf( "A/Thailand/2004", 450 );
        final PhylogenyNode d = sizedLeaf( "A/Vietnam/2004", 1800 );
        final PhylogenyNode e = sizedLeaf( "A/duck/Hunan/2016", 9800 );
        final PhylogenyNode f = sizedLeaf( "A/chicken/Jiangsu/2016", 24000 );
        final PhylogenyNode g = sizedLeaf( "A/Shanghai/2013", 51000 );
        final PhylogenyNode h = sizedLeaf( "A/Anhui/2013", 88000 );
        final PhylogenyNode root = clade( 0, clade( 0.05, a, b ),
                                          clade( 0.04, clade( 0.03, c, d ),
                                                 clade( 0.03, clade( 0.02, e, f ), clade( 0.02, g, h ) ) ) );
        return tree( root, "Size by metadata (demo)",
                     "Synthetic avian-influenza tree. Each tip carries a numeric 'read_count' metadata field. "
                             + "Try Size by: read_count -- the tip symbol AREA is proportional to the value." );
    }

    // ----- "Node Style": a few tips carry a per-node visual style (font style/size/colour + node shape/fill/size/
    //       colour). Turn on "Use Visual Styles" to see them, then click a node -> "Node Style" (or select/search
    //       nodes -> Tools -> "Node Style for Selected Nodes...") to change any node's style.
    private static Phylogeny nodeVisualStylesTree() {
        final PhylogenyNode a = styledLeaf( "Homo sapiens", Font.BOLD, 18, new Color( 0xD0, 0x00, 0x00 ),
                                            NodeShape.CIRCLE, NodeFill.SOLID, 14f, new Color( 0xD0, 0x00, 0x00 ) );
        final PhylogenyNode b = styledLeaf( "Pan troglodytes", Font.ITALIC, 14, new Color( 0x00, 0x66, 0xCC ),
                                            NodeShape.RECTANGLE, NodeFill.SOLID, 10f, new Color( 0x00, 0x66, 0xCC ) );
        final PhylogenyNode c = leaf( "Gorilla gorilla" ); // unstyled -- the default look, for comparison
        final PhylogenyNode d = styledLeaf( "Mus musculus", Font.PLAIN, 12, new Color( 0x00, 0x88, 0x00 ),
                                            NodeShape.CIRCLE, NodeFill.NONE, 9f, new Color( 0x00, 0x88, 0x00 ) );
        final PhylogenyNode e = styledLeaf( "Rattus norvegicus", Font.PLAIN, 12, new Color( 0xC8, 0x7A, 0x00 ),
                                            NodeShape.DIAMOND, NodeFill.SOLID, 12f, new Color( 0xC8, 0x7A, 0x00 ) );
        final PhylogenyNode root = clade( 0, clade( 0.05, clade( 0.03, a, b ), c ), clade( 0.04, d, e ) );
        return tree( root, "Node Style (demo)",
                     "A few tips carry a per-node visual style (font + node mark). Turn on \"Use Visual Styles\", "
                             + "then click a node -> \"Node Style\", or select/search nodes and use Tools -> \"Node "
                             + "Style for Selected Nodes...\", to change the font (style/size/colour) and node mark "
                             + "(shape/fill/size/colour)." );
    }


    // ----- click targets: large node marks beside plain tips. In the window as it opens (900 px wide, at most 900 px
    //       tall: the screen may cap the height) each ring is taller
    //       than the rows are apart, so its click square covers its neighbours' nodes: the NEAREST node wins (a click
    //       right on a plain tip opens it). Both orders in every clade -- (large, plain) and (plain, large) -- because
    //       the old rule, the first in postorder, got only the first wrong. Two tips with a node size of 0 keep the
    //       9 x 9 px minimum target. NodeHitTargetTest measures all of it on this file in a real window.
    static final int CLICK_TARGETS_RING_SIZE = 48;

    private static Phylogeny nodeClickTargetsTree() {
        final List<PhylogenyNode> clades = new ArrayList<>();
        for( int k = 1; k <= 10; ++k ) {
            final String a = String.format( "%02d", ( 2 * k ) - 1 );
            final String b = String.format( "%02d", 2 * k );
            clades.add( clade( 0.04, clade( 0.02, markLeaf( "large_" + a, CLICK_TARGETS_RING_SIZE ), leaf( "plain_" + a ) ),
                               clade( 0.02, leaf( "plain_" + b ), markLeaf( "large_" + b, CLICK_TARGETS_RING_SIZE ) ) ) );
        }
        clades.add( clade( 0.04, markLeaf( "no_mark_1", 0 ), markLeaf( "no_mark_2", 0 ) ) );
        final PhylogenyNode root = clade( 0, clades.toArray( new PhylogenyNode[ 0 ] ) );
        return tree( root, "Click targets (demo)",
                     "Large node marks (48 px rings) beside plain tips, on a schematic tree. In the window as it opens "
                             + "(900 px wide, at most 900 px tall) each ring is taller than the rows are apart, so its "
                             + "click square covers "
                             + "its neighbours' nodes. Hover or click: the hover card and the node menu go to the node "
                             + "NEAREST the pointer -- a click right on a plain tip opens that tip, never the large "
                             + "one around it. The two no_mark tips have a node size of 0 (no mark is drawn) and are "
                             + "still a 9 x 9 px target." );
    }

    /** A tip whose node mark is a ring of {@code size} px (0: no mark), in a node style. */
    private static PhylogenyNode markLeaf( final String name, final float size ) {
        final PhylogenyNode n = leaf( name );
        n.getNodeData().setNodeVisualData( nodeMark( NodeShape.CIRCLE, NodeFill.NONE, size, new Color( 0x26, 0x75, 0xBF ) ) );
        return n;
    }

    // ----- "Node data editor": a small gene-family tree whose nodes carry one of EVERYTHING the editor handles --
    //       taxonomy (with id / code / rank / synonym / URI), TWO sequences on one tip (protein + mRNA), branch
    //       confidences, a dated internal node with duplication/speciation events, a distribution with a point,
    //       a literature reference, and typed properties. The node menu's "Edit Node Data" on the human tip.
    private static Phylogeny nodeDataEditorTree() throws PhyloXmlDataFormatException {
        final PhylogenyNode human = geneTip( "BRCA1_HUMAN", "Homo sapiens", "HUMAN", "9606", "human", "species",
                                             "P38398", "MDLSALRVEEVQNVINAMQKILECPICLELIKEPVSTKCDHIFCKFCMLKLLNQKKGPSQCPLCKNDITKRSLQ" );
        human.getNodeData().getTaxonomy().getSynonyms().add( "man" );
        human.getNodeData().getTaxonomy().addUri( uri( "https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=9606" ) );
        final Sequence mrna = new Sequence();
        mrna.setName( "BRCA1 mRNA" );
        mrna.setType( "rna" );
        mrna.setAccession( new Accession( "NM_007294", "RefSeq" ) );
        mrna.setLocation( "chr17:43044295-43125483" );
        human.getNodeData().addSequence( mrna ); // a SECOND sequence on the same tip
        final List<Point> pts = new ArrayList<>();
        pts.add( new Point( "WGS84", new BigDecimal( "37.77" ), new BigDecimal( "-122.42" ), new BigDecimal( "16" ),
                            "m" ) );
        human.getNodeData().setDistribution( new Distribution( "San Francisco sample site", pts ) );
        num( human, "data:expression_tpm", "12.4" );
        cat( human, "data:tissue", "breast" );
        final PhylogenyNode chimp = geneTip( "BRCA1_PANTR", "Pan troglodytes", "PANTR", "9598", "chimpanzee",
                                             "species", "Q9GKK8", "MDLSALRVEEVQNVINAMQKILECPICLELIKEPVSTKCDHIFCKFCMLKLLNQKKGPSQCPLCKNDITKRSLQ" );
        num( chimp, "data:expression_tpm", "9.8" );
        cat( chimp, "data:tissue", "breast" );
        final PhylogenyNode macaque = geneTip( "BRCA1_MACMU", "Macaca mulatta", "MACMU", "9544", "rhesus macaque",
                                               "species", "Q6J6I8", "MDLSAVRVEEVQNVINAMQKILECPICLELIKEPVSTKCDHIFCKFCMLKLLNQKKGPSQCPLCKNDITKRSLQ" );
        num( macaque, "data:expression_tpm", "7.1" );
        final PhylogenyNode mouse = geneTip( "BRCA1_MOUSE", "Mus musculus", "MOUSE", "10090", "house mouse",
                                             "species", "P48754", "MDLSAVRIQEVQNVLHAMQKILECPICLELIKEPVSTQCDHIFCKFCMLKLLNQKKGPSQCPLCKNEITKRSLQ" );
        num( mouse, "data:expression_tpm", "15.2" );
        cat( mouse, "data:tissue", "mammary gland" );
        final PhylogenyNode rat = geneTip( "BRCA1_RAT", "Rattus norvegicus", "RAT", "10116", "brown rat", "species",
                                           "O54952", "MDLSAVRIQEVQNVLHAMQKILECPICLELIKEPVSTQCDHIFCKFCMLKLLNQKKGPSQCPLCKNEITKRSLQ" );
        num( rat, "data:expression_tpm", "13.9" );
        final PhylogenyNode apes = clade( 0.03, human, chimp );
        apes.setName( "Hominini" );
        apes.getBranchData().addConfidence( new Confidence( 100, "bootstrap" ) );
        final PhylogenyNode primates = clade( 0.05, apes, macaque );
        primates.setName( "Catarrhini" );
        primates.getBranchData().addConfidence( new Confidence( 98, "bootstrap" ) );
        primates.getBranchData().addConfidence( new Confidence( 0.99, "probability" ) );
        primates.getNodeData().setDate( new Date( "primate crown", new BigDecimal( "29" ), new BigDecimal( "25" ),
                                                  new BigDecimal( "34" ), "mya" ) );
        final Taxonomy primate_tax = new Taxonomy();
        primate_tax.setScientificName( "Catarrhini" );
        primate_tax.setRank( "infraorder" );
        primates.getNodeData().addTaxonomy( primate_tax );
        final PhylogenyNode rodents = clade( 0.06, mouse, rat );
        rodents.setName( "Murinae" );
        rodents.getBranchData().addConfidence( new Confidence( 100, "bootstrap" ) );
        final PhylogenyNode root = clade( 0, primates, rodents );
        root.setName( "BRCA1 orthologs" );
        root.getNodeData().setEvent( new Event( 0, 1, 0 ) );
        root.getNodeData().setDate( new Date( "primate-rodent split", new BigDecimal( "90" ), new BigDecimal( "85" ),
                                              new BigDecimal( "97" ), "mya" ) );
        root.getNodeData().setReference( new Reference( "Miki Y et al. (1994) A strong candidate for the breast and "
                + "ovarian cancer susceptibility gene BRCA1. Science 266:66-71", "10.1126/science.7545954" ) );
        return tree( root, "Node Data Editor (demo)",
                     "Every kind of node data the editor handles, on a small BRCA1 ortholog tree: taxonomy, two "
                             + "sequences on the human tip, confidences, a dated node with a speciation event, a "
                             + "distribution, a reference, and typed metadata fields. Click a node and choose \"Edit "
                             + "Node Data\". Schematic sequences (truncated), not real data." );
    }

    // ----- "Node data links": five records from five databases on a SCHEMATIC tree (the topology means nothing),
    //       each value a link in Display Node Data. Every identifier is a real record (checked 2026-10-30): BRCA1
    //       (UniProt P38398, its InterPro/Ensembl/Gene cross-references and Pfam domains at UniProt's positions,
    //       the 1994 paper), Guaroa virus (NCBI protein), bat SARS coronavirus HKU3-1 (a UniProt taxonomy id and
    //       code), BtVs-BetaCoV/SC2013 (a GENOME accession on a protein sequence: it opens NCBI Nucleotide), and
    //       Bundibugyo virus (a Pathoplexus record), MERS-CoV with a pdb_ids field. The twin,
    //       node-data-links-none.xml, must link nothing.
    private static Phylogeny nodeDataLinksTree() throws PhyloXmlDataFormatException {
        final PhylogenyNode brca1 = linkTip( "BRCA1_HUMAN", "Homo sapiens", "HUMAN", "9606", "ncbi" );
        final Sequence s = linkSequence( brca1, "Breast cancer type 1 susceptibility protein", "protein", "P38398",
                                         "UniProt" );
        s.setSymbol( "BRCA1" );
        s.addCrossReference( new Accession( "IPR011364", "interpro" ) );
        s.addCrossReference( new Accession( "IPR001357", "interpro" ) );
        s.addCrossReference( new Accession( "IPR001841", "interpro" ) );
        s.addCrossReference( new Accession( "ENSG00000012048", "ensembl" ) );
        s.addCrossReference( new Accession( "672", "geneid" ) );
        // three of BRCA1's structures: PDB cross-references open RCSB PDB (an upper-case source and a comment, as
        // UniProt exports write them, read the same)
        s.addCrossReference( new Accession( "1JM7", "pdb" ) );
        s.addCrossReference( new Accession( "1JNX", "pdb" ) );
        s.addCrossReference( new Accession( "1T15", "PDB", "X-ray" ) );
        // no E-values: a domain saved without a confidence must come back when the file is opened (until 0.11.195
        // the reader dropped it); DemoTreesTest counts these three domains' links
        final DomainArchitecture da = new DomainArchitecture();
        da.addDomain( new ProteinDomain( "zf-C3HC4", 24, 65, "PF00097" ) );
        da.addDomain( new ProteinDomain( "BRCT", 1642, 1736, "PF00533" ) );
        da.addDomain( new ProteinDomain( "BRCT", 1756, 1855, "PF00533" ) );
        da.setTotalLength( 1863 );
        s.setDomainArchitecture( da );
        brca1.getNodeData().setReference( new Reference( "Miki Y et al. (1994) A strong candidate for the breast and "
                + "ovarian cancer susceptibility gene BRCA1. Science 266:66-71", "10.1126/science.7545954" ) );
        addProperty( brca1, "data:gene_page", "https://www.ncbi.nlm.nih.gov/gene/672", "xsd:string" );
        final PhylogenyNode guaroa = linkTip( "Guaroa_virus|AKC42486.1", "Guaroa virus", null, "80941", "ncbi" );
        linkSequence( guaroa, "polymerase [Guaroa virus]", "protein", "AKC42486.1", "ncbi" );
        final PhylogenyNode hku3 = linkTip( "AAY88866", "Bat SARS coronavirus HKU3-1", "BCHK3", "333387", "uniprot" );
        final Sequence spike = linkSequence( hku3, "Bat SARS coronavirus HKU3-1 spike glycoprotein", "protein",
                                             "AAY88866", "ncbi" );
        spike.setGeneName( "S" );
        spike.addCrossReference( new Accession( "IPR002552", "interpro" ) );
        spike.addCrossReference( new Accession( "IPR018548", "interpro" ) );
        spike.addCrossReference( new Accession( "Q3LZX1", "uniprot" ) );
        final PhylogenyNode sc2013 = linkTip( "KJ473821", "BtVs-BetaCoV/SC2013", null, "1495253", "uniprot" );
        linkSequence( sc2013, "BtVs-BetaCoV/SC2013, complete genome", "protein", "KJ473821", "ncbi" );
        final PhylogenyNode bdbv = linkTip( "PP_006XHL9.4", "Bundibugyo virus", null, "565995", "ncbi" );
        linkSequence( bdbv, "Bundibugyo ebolavirus", "dna", "PP_006XHL9.4", "pathoplexus" )
                .addUri( new Uri( URI.create( "https://pathoplexus.org/seq/PP_006XHL9.4" ), "pathoplexus record",
                                  null ) );
        // a metadata field NAMED for PDB identifiers lists them (as a structure-aware pipeline writes it): each
        // identifier is a link, and the node menu's "Open PDB" offers each
        final PhylogenyNode mers = linkTip( "MERS-CoV_EMC/2012|AFS88936.1",
                                            "Middle East respiratory syndrome-related coronavirus", null, "1335626",
                                            "ncbi" );
        linkSequence( mers, "spike glycoprotein [Middle East respiratory syndrome-related coronavirus]", "protein",
                      "AFS88936.1", "ncbi" );
        addProperty( mers, "data:pdb_ids", "4KQZ,4L3N,5X4R,5X59", "xsd:string" );
        final PhylogenyNode root = clade( 0, clade( 0.05, brca1, guaroa ), clade( 0.05, hku3, sc2013, bdbv, mers ) );
        return tree( root, "Node Data Links (demo)",
                     "Six real records on a schematic tree (the topology means nothing). Click a tip and choose "
                             + "\"Display Node Data\": the scientific name, taxonomy code and identifier, the "
                             + "accession, cross-references, URIs, domains, the DOI, a metadata web address and the "
                             + "PDB identifiers of a pdb_ids field are links that open the page they name in your "
                             + "browser; the node menu's \"Open PDB\" opens the PDB entries." );
    }

    /** The twin of {@link #nodeDataLinksTree}: node data that names no page we know -- nothing may link. */
    private static Phylogeny nodeDataLinksNoneTree() throws PhyloXmlDataFormatException {
        final PhylogenyNode bvbrc = leaf( "img_2511231064" ); // an IMG gene id: a source we do not know
        final Sequence s = linkSequence( bvbrc, "Type II topoisomerase subunit", "protein", "2511231064", "img" );
        s.addUri( new Uri( URI.create( "file:///data/genomes/1000.9.fasta" ), "local copy", null ) );
        bvbrc.getNodeData().setReference( new Reference( "Unpublished (no DOI)" ) );
        cat( bvbrc, "data:note", "see the IMG record" ); // mentions a database, is not an address
        final PhylogenyNode ecoli = leaf( "dnaA_E_coli" );
        final Taxonomy gtdb = new Taxonomy(); // a GTDB taxon as the id, and a common name (never a link)
        gtdb.setIdentifier( new Identifier( "s__Escherichia coli", "gtdb" ) );
        gtdb.setCommonName( "E. coli" );
        ecoli.getNodeData().setTaxonomy( gtdb );
        final Sequence dnaa = new Sequence();
        dnaa.setName( "chromosomal replication initiator protein DnaA" );
        dnaa.setType( "protein" );
        dnaa.addCrossReference( new Accession( "eco:b3702", "kegg" ) ); // KEGG: a source we do not know
        ecoli.getNodeData().addSequence( dnaa );
        final PhylogenyNode itis = leaf( "tsn_180092" );
        final Taxonomy t = new Taxonomy(); // ITIS's number for Homo sapiens: a provider we do not know
        t.setIdentifier( new Identifier( "180092", "itis" ) );
        t.setCommonName( "human" );
        itis.getNodeData().setTaxonomy( t );
        final PhylogenyNode shape = leaf( "XYZ12345678" ); // an NCBI accession of no known shape and no type
        linkSequence( shape, "an accession of unknown shape", null, "XYZ12345678", "ncbi" );
        cat( shape, "data:pdb_ids", "none" ); // a field of PDB identifiers listing none (as a pipeline writes it)
        final PhylogenyNode root = clade( 0, clade( 0.05, bvbrc, ecoli ), clade( 0.05, itis, shape ) );
        return tree( root, "Node Data Links: none (demo)",
                     "The twin of node-data-links.xml: node data that names no page Archaeopteryx knows how to open "
                             + "(an IMG gene id, a GTDB and an ITIS taxonomy id, a KEGG cross-reference, a "
                             + "file: URI, a reference without a DOI, an NCBI accession of unknown shape and no "
                             + "type, a pdb_ids field saying none). Display Node Data shows every value as plain "
                             + "text: no links, and the node menu's \"Open PDB\" is greyed." );
    }

    // ----- the twin of genome-regions.xml (which is Archaeopteryx.js's synthetic file, byte for byte, kept by hand):
    //       a GENE-FAMILY tree. Each tip is one protein and says where its gene lies, in the gene track's own
    //       grammar -- but a tip with ONE located gene is no genome, so the track must not be offered.
    private static Phylogeny genomeRegionsNoneTree() throws PhyloXmlDataFormatException {
        final String[][] genes = { { "dnaK_S01", "ctg01:6501-7500(+)", "fig|1000.1.peg.6" },
                { "dnaK_S02", "ctg02:6501-7500(+)", "fig|1000.2.peg.6" }, { "dnaK_S03", "ctg03:6501-7500(-)", "fig|1000.3.peg.6" },
                { "dnaK_S05", "ctg05:6501-7500(+)", "fig|1000.5.peg.6" }, { "dnaK_S06", "ctg06:6501-7500(-)", "fig|1000.6.peg.6" },
                { "dnaK_S07", "ctg07:5401-6400(+)", "fig|1000.7.peg.5" } };
        final PhylogenyNode[] tips = new PhylogenyNode[ genes.length ];
        for( int i = 0; i < genes.length; ++i ) {
            tips[ i ] = leaf( genes[ i ][ 0 ] );
            tips[ i ].setDistanceToParent( 0.02 + ( 0.01 * ( i % 3 ) ) );
            final Sequence s = linkSequence( tips[ i ], "Molecular chaperone", "protein", genes[ i ][ 2 ], "BV-BRC" );
            s.setSymbol( "synF" );
            s.setLocation( genes[ i ][ 1 ] );
            s.addAnnotation( new Annotation( "fam:F006" ) );
        }
        final PhylogenyNode root = clade( 0, clade( 0.03, clade( 0.02, tips[ 0 ], tips[ 1 ] ), tips[ 2 ] ),
                                          clade( 0.04, clade( 0.01, tips[ 3 ], tips[ 4 ] ), tips[ 5 ] ) );
        return tree( root, "Genome regions: none (demo)",
                     "The twin of genome-regions.xml: a gene-family tree. Every tip is one protein whose sequence says "
                             + "where its gene lies (contig:start-end(strand)) and names its family -- but one located "
                             + "gene on a tip is not a genome region, so the \"Genome Regions\" checkbox is not offered "
                             + "and no gene track is drawn." );
    }

    private static PhylogenyNode linkTip( final String name, final String scientific_name, final String code,
                                          final String tax_id, final String provider )
            throws PhyloXmlDataFormatException {
        final PhylogenyNode n = leaf( name );
        final Taxonomy t = new Taxonomy();
        t.setScientificName( scientific_name );
        if ( code != null ) {
            t.setTaxonomyCode( code );
        }
        t.setIdentifier( new Identifier( tax_id, provider ) );
        n.getNodeData().setTaxonomy( t );
        return n;
    }

    private static Sequence linkSequence( final PhylogenyNode n, final String name, final String type,
                                          final String accession, final String source )
            throws PhyloXmlDataFormatException {
        final Sequence s = new Sequence();
        s.setName( name );
        if ( type != null ) {
            s.setType( type );
        }
        s.setAccession( new Accession( accession, source ) );
        n.getNodeData().addSequence( s );
        return s;
    }

    // ---- tree properties (View > Tree Properties, Cmd-I): every section of the window has something to show ----
    //      tree-level identifier / type / branch-length unit, TWO kinds of support values, a polytomy and a
    //      zero-length branch (branch-length sanity), and mixed annotation coverage (some tips with taxonomy and
    //      sequences, some without; dates on internal nodes; properties on a subset; a duplication event).
    private static Phylogeny treePropertiesTree() throws PhyloXmlDataFormatException {
        final String seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWSTPSELGHAGLNGDILVWNPVLEDAFELSSMGIRVDADTLKHQLALTGDEDRLELEWHQALLRGEMPQTIGGGIGQSRLTMLLLQLPHIGQVQCGVWPAAVRESVPSLL";
        final PhylogenyNode human = geneTip( "MYH7_HUMAN", "Homo sapiens", "HUMAN", "9606", "human", "species",
                                             "P12883", seq.substring( 0, 60 ) );
        num( human, "data:expression_tpm", "48.2" );
        cat( human, "data:tissue", "heart" );
        final PhylogenyNode chimp = geneTip( "MYH7_PANTR", "Pan troglodytes", "PANTR", "9598", "chimpanzee",
                                             "species", "H2QIM6", seq.substring( 0, 60 ) );
        num( chimp, "data:expression_tpm", "44.9" );
        final PhylogenyNode mouse = geneTip( "MYH7_MOUSE", "Mus musculus", "MOUSE", "10090", "house mouse",
                                             "species", "Q91Z83", seq.substring( 0, 60 ) );
        num( mouse, "data:expression_tpm", "51.0" );
        cat( mouse, "data:tissue", "heart" );
        // three tips with only a name (no taxonomy, no sequence): the coverage section shows the gap
        final PhylogenyNode chicken = leaf( "MYH7_CHICK" );
        final PhylogenyNode frog = leaf( "MYH7_XENLA" );
        final PhylogenyNode zebrafish = leaf( "myh7_zebrafish" );
        zebrafish.setDistanceToParent( 0 ); // a zero-length branch
        // a taxonomy-only tip, a distribution on one tip
        final PhylogenyNode coelacanth = leaf( "MYH7_LATCH" );
        final Taxonomy lat = new Taxonomy();
        lat.setScientificName( "Latimeria chalumnae" );
        lat.setTaxonomyCode( "LATCH" );
        lat.setIdentifier( new Identifier( "7897", "ncbi" ) );
        lat.setRank( "species" );
        coelacanth.getNodeData().addTaxonomy( lat );
        final List<Point> pts = new ArrayList<>();
        pts.add( new Point( "WGS84", new BigDecimal( "-29.87" ), new BigDecimal( "31.03" ), null, null ) );
        coelacanth.getNodeData().setDistribution( new Distribution( "Comoros / KwaZulu-Natal", pts ) );
        // a paralog pair under a duplication
        final PhylogenyNode human_b = geneTip( "MYH6_HUMAN", "Homo sapiens", "HUMAN", "9606", "human", "species",
                                               "P13533", seq.substring( 10, 70 ) );
        final PhylogenyNode mouse_b = geneTip( "MYH6_MOUSE", "Mus musculus", "MOUSE", "10090", "house mouse",
                                               "species", "Q02566", seq.substring( 10, 70 ) );
        final PhylogenyNode apes = support( clade( 0.03, human, chimp ), 100, 1.0 );
        apes.setName( "Hominini" );
        final PhylogenyNode myh7_mammals = support( clade( 0.05, apes, mouse ), 97, 0.99 );
        myh7_mammals.getNodeData().setDate( new Date( "eutherian crown", new BigDecimal( "90" ), null, null, "mya" ) );
        final PhylogenyNode myh7_tetrapods = support( clade( 0.06, myh7_mammals, chicken, frog ), 72, 0.81 ); // polytomy
        myh7_tetrapods.setName( "Tetrapoda" );
        myh7_tetrapods.getNodeData().setDate( new Date( "tetrapod crown", new BigDecimal( "350" ), null, null, "mya" ) );
        final PhylogenyNode myh7 = support( clade( 0.08, myh7_tetrapods, coelacanth, zebrafish ), 88, 0.93 );
        myh7.setName( "MYH7" );
        final PhylogenyNode myh6 = support( clade( 0.11, human_b, mouse_b ), 100, 1.0 );
        myh6.setName( "MYH6" );
        final PhylogenyNode root = clade( 0, myh7, myh6 );
        root.setName( "MYH6/MYH7" );
        root.getNodeData().setEvent( new Event( 1, 0, 0 ) ); // the gene duplication
        final Phylogeny phy = tree( root, "Myosin heavy chain MYH6/MYH7 (demo)",
                                    "A small myosin heavy-chain gene family: MYH7 orthologs in seven vertebrates and "
                                            + "the MYH6 paralog pair under a duplication. Made for View > Tree "
                                            + "Properties (Cmd-I): every section has something to say -- tree-level "
                                            + "identifier, type and branch-length unit (editable), two kinds of "
                                            + "support values, a polytomy and a zero-length branch, and a coverage "
                                            + "map of which tips carry taxonomy, sequences, dates, a distribution "
                                            + "and metadata. Schematic sequences, not real data." );
        phy.setIdentifier( new Identifier( "demo:myh6-myh7", "archaeopteryx" ) );
        phy.setType( "gene tree" );
        phy.setDistanceUnit( "substitutions/site" );
        return phy;
    }

    /** Adds a bootstrap and a posterior-probability confidence to the branch above {@code n}. */
    private static PhylogenyNode support( final PhylogenyNode n, final double bootstrap, final double probability ) {
        n.getBranchData().addConfidence( new Confidence( bootstrap, "bootstrap" ) );
        n.getBranchData().addConfidence( new Confidence( probability, "probability" ) );
        return n;
    }

    private static PhylogenyNode geneTip( final String name, final String species, final String code, final String tax_id,
                                          final String common_name, final String rank, final String accession,
                                          final String mol_seq ) throws PhyloXmlDataFormatException {
        final PhylogenyNode n = leaf( name );
        final Taxonomy t = new Taxonomy();
        t.setScientificName( species );
        t.setTaxonomyCode( code );
        t.setIdentifier( new Identifier( tax_id, "ncbi" ) );
        t.setCommonName( common_name );
        t.setRank( rank );
        n.getNodeData().addTaxonomy( t );
        final Sequence s = new Sequence();
        s.setName( name );
        s.setSymbol( "BRCA1" );
        s.setGeneName( "BRCA1" );
        s.setType( "protein" );
        s.setAccession( new Accession( accession, "UniProt" ) );
        s.setMolecularSequence( mol_seq );
        s.addUri( uri( "https://www.uniprot.org/uniprotkb/" + accession ) );
        n.getNodeData().addSequence( s );
        return n;
    }

    private static Uri uri( final String s ) {
        return new Uri( URI.create( s ) );
    }

    private static PhylogenyNode styledLeaf( final String name, final int font_style, final int font_size,
                                             final Color font_color, final NodeShape shape, final NodeFill fill,
                                             final float node_size, final Color node_color ) {
        final PhylogenyNode n = leaf( name );
        final NodeVisualData vis = nodeMark( shape, fill, node_size, node_color );
        vis.setFontName( "Source Sans 3" );
        vis.setFontStyle( font_style );
        vis.setFontSize( font_size );
        vis.setFontColor( font_color );
        n.getNodeData().setNodeVisualData( vis );
        return n;
    }

    /** A node style holding just a node mark: shape, fill, size, colour (the font left unset). */
    private static NodeVisualData nodeMark( final NodeShape shape, final NodeFill fill, final float size,
                                            final Color color ) {
        final NodeVisualData vis = new NodeVisualData();
        vis.setShape( shape );
        vis.setFillType( fill );
        vis.setSize( size );
        vis.setNodeColor( color );
        return vis;
    }

    private static PhylogenyNode sizedLeaf( final String name, final int read_count ) {
        final PhylogenyNode n = leaf( name );
        num( n, "data:read_count", Integer.toString( read_count ) );
        return n;
    }

    // ----- "Color by property": a categorical property (host) for the palette AND a numeric one (year) for the
    //       blue->red gradient. Load -> "Color by: host" (categories) or "Color by: year" (gradient).
    private static Phylogeny colorByPropertyTree() {
        final PhylogenyNode[] tips = {
                hostYear( "A/California/2009", "Human", 2009 ),
                hostYear( "A/swine/Iowa/2010", "Swine", 2010 ),
                hostYear( "A/duck/Guangdong/2013", "Avian", 2013 ),
                hostYear( "A/Shanghai/2013", "Human", 2013 ),
                hostYear( "A/equine/Mongolia/2011", "Equine", 2011 ),
                hostYear( "A/canine/Florida/2015", "Canine", 2015 ),
                hostYear( "A/chicken/Jiangsu/2017", "Avian", 2017 ),
                hostYear( "A/swine/Shandong/2018", "Swine", 2018 ),
                hostYear( "A/Cambodia/2021", "Human", 2021 ),
                hostYear( "A/duck/Vietnam/2024", "Avian", 2024 ),
                // environmental samples with NO host annotation: the legend's dashed "no value" row counts them
                hostYear( "A/environment/Hunan/2016", null, 2016 ),
                hostYear( "A/environment/Fujian/2019", null, 2019 ) };
        final PhylogenyNode root = clade( 0, clade( 0.06, tips[ 0 ], tips[ 1 ], tips[ 4 ], tips[ 10 ] ),
                                          clade( 0.05, clade( 0.03, tips[ 2 ], tips[ 3 ], tips[ 6 ], tips[ 11 ] ),
                                                 clade( 0.04, tips[ 5 ], tips[ 7 ], tips[ 8 ], tips[ 9 ] ) ) );
        return tree( root, "Color by metadata (demo)",
                     "Synthetic influenza-surveillance tree. Each tip has a categorical 'host' and a numeric 'year'; "
                             + "two environmental samples carry no host. Try Color by: host (a distinct color per "
                             + "host; the legend's dashed 'no value' row counts the host-less tips) or Color by: "
                             + "year (a numeric gradient)." );
    }

    // ----- "Color Branches": the Color-by field paints the branches. Five named clades, one per case of the rule:
    //       humans (one value: colored), birds (one value, nested: colored all the way down), mixed (two values:
    //       default ink), gap (one value and a tip without one: default ink), inferred (two values under a node
    //       that states its own: the node's).
    private static Phylogeny colorBranchesTree() {
        final PhylogenyNode humans = named( "humans", clade( 0.05, host( "A/Texas/2012", "Human" ),
                                                             host( "A/Perth/2014", "Human" ), host( "A/Kansas/2017", "Human" ) ) );
        final PhylogenyNode birds = named( "birds", clade( 0.03, host( "A/duck/Hunan/2011", "Avian" ),
                                                           host( "A/goose/Qinghai/2013", "Avian" ),
                                                           named( "birds_inner", clade( 0.02, host( "A/chicken/Anhui/2016", "Avian" ),
                                                                                        host( "A/teal/Egypt/2018", "Avian" ) ) ) ) );
        final PhylogenyNode mixed = named( "mixed", clade( 0.03, host( "A/Ohio/2015", "Human" ),
                                                           host( "A/swine/Ohio/2015", "Swine" ) ) );
        final PhylogenyNode gap = named( "gap", clade( 0.05, host( "A/swine/Iowa/2019", "Swine" ),
                                                       host( "A/swine/Minnesota/2020", "Swine" ),
                                                       host( "A/environment/Iowa/2020", null ) ) );
        final PhylogenyNode inferred = named( "inferred", clade( 0.05, host( "A/bat/Peru/2010", "Bat" ),
                                                                 host( "A/Lima/2011", "Human" ) ) );
        cat( inferred, "data:host", "Bat" ); // an inferred ancestral host
        final PhylogenyNode root = clade( 0, humans, clade( 0.04, birds, mixed ), gap, inferred );
        return tree( root, "Color Branches (demo)",
                     "Synthetic influenza tree, one clade per case of the rule. 'Color by: host' paints a branch in "
                             + "the color of its node's own host, else of the one host everything below it shares: "
                             + "humans and birds are colored, mixed (two hosts) and gap (a tip without a host) keep "
                             + "the default color, and inferred wears the host its own node states." );
    }

    // ----- "Show Only Matches": the search as a filter. One clade per case of the rule: swine_2009 (a clade found by
    //       its NAME is shown whole, its human tip too), inferred (a region stated on an ancestor stands for the tips
    //       below that state none: Asia above a tip in Asia, one in Europe and two silent ones) and, inside it, moved
    //       (a nearer ancestor stating another region ends the claim: Europe above a tip in Europe and a silent one).
    private static Phylogeny showOnlyMatchesTree() {
        final PhylogenyNode swine = named( "swine_2009", clade( 0.05, dated( hostRegion( "A/swine/Iowa/2009", "Swine", "America" ), "2009.30" ),
                                                                dated( hostRegion( "A/swine/Ohio/2009", "Swine", "America" ), "2009.35" ),
                                                                dated( hostRegion( "A/Mexico/2009", "Human", "America" ), "2009.25" ) ) );
        final PhylogenyNode moved = named( "moved", clade( 0.03, dated( hostRegion( "A/Rome/2014", "Human", "Europe" ), "2014.10" ),
                                                           dated( hostRegion( "A/isolate_31/2014", "Human", null ), "2014.60" ) ) );
        cat( moved, "data:region", "Europe" ); // an inferred location
        final PhylogenyNode inferred = named( "inferred", clade( 0.04, dated( hostRegion( "A/Hanoi/2011", "Human", "Asia" ), "2011.20" ),
                                                                 dated( hostRegion( "A/Paris/2012", "Human", "Europe" ), "2012.40" ),
                                                                 dated( hostRegion( "A/isolate_17/2012", "Human", null ), "2012.70" ),
                                                                 dated( hostRegion( "A/isolate_22/2013", "Human", null ), "2013.15" ), moved ) );
        cat( inferred, "data:region", "Asia" ); // an inferred location
        final PhylogenyNode birds = named( "birds", clade( 0.06, dated( hostRegion( "A/duck/Hunan/2011", "Avian", "Asia" ), "2011.80" ),
                                                           dated( hostRegion( "A/goose/Berlin/2013", "Avian", "Europe" ), "2013.50" ),
                                                           dated( hostRegion( "A/teal/Cairo/2018", "Avian", "Africa" ), "2018.90" ) ) );
        final PhylogenyNode root = clade( 0, swine, clade( 0.03, inferred, birds ),
                                          clade( 0.07, dated( hostRegion( "A/Perth/2014", "Human", "Oceania" ), "2014.45" ),
                                                 dated( hostRegion( "A/Kansas/2017", "Human", "America" ), "2017.05" ) ) );
        return tree( root, "Show Only Matches (demo)",
                     "Synthetic influenza tree for the search as a filter. Tick 'Show Only Matches' under 'Search "
                             + "Options' and search: 'swine_2009' names a clade, shown whole; 'Asia' is stated by two "
                             + "tips and by the node inferred, which stands for the two tips below it that state no "
                             + "region; 'Europe' is stated by three tips and by the node moved, which stands for its "
                             + "one tip without a region. Every tip has a date (data:num_date, a decimal year): the "
                             + "From and To sliders under 'Dates' show only the tips of a time span. With the tree coloured "
                             + "by region, a click on a count in the legend shows only that row's tips, and the regions "
                             + "not among the tips shown stay in the legend, dimmed." );
    }

    private static PhylogenyNode dated( final PhylogenyNode n, final String decimal_year ) {
        num( n, "data:num_date", decimal_year );
        return n;
    }

    private static PhylogenyNode hostRegion( final String name, final String host, final String region ) {
        final PhylogenyNode n = host( name, host );
        if ( region != null ) {
            cat( n, "data:region", region );
        }
        return n;
    }

    private static PhylogenyNode host( final String name, final String host ) {
        final PhylogenyNode n = leaf( name );
        if ( host != null ) {
            cat( n, "data:host", host );
        }
        return n;
    }

    private static PhylogenyNode named( final String name, final PhylogenyNode n ) {
        n.setName( name );
        return n;
    }

    private static PhylogenyNode hostYear( final String name, final String host, final int year ) {
        final PhylogenyNode n = leaf( name );
        if ( host != null ) { // null = no host annotation at all (feeds the legend's "no value" row)
            cat( n, "data:host", host );
        }
        num( n, "data:year", Integer.toString( year ) );
        return n;
    }


    // ----- "Color by: a taxonomic rank comes first" (the two-priority rule, Christian 2026-10-27): a 3-genus
    //       vipr:Genus beside a 10-host vipr:Host that OUTSCORES it (more values, spread more evenly) and a numeric
    //       vipr:Year. Load -> coloured by genus. The twin carries the genus on 4 of 13 tips only: sparse, so it
    //       takes its usual low place and the tree opens on Host.
    private static Phylogeny colorByRankPriorityTree( final boolean sparse ) {
        final String[][] rows = { // name, genus, host, year -- 10 distinct hosts and 13 distinct years over 13 tips
                { "isolate_01", "Betacoronavirus", "Human", "2003" }, { "isolate_02", "Betacoronavirus", "Bat", "2013" },
                { "isolate_03", "Betacoronavirus", "Camel", "2014" }, { "isolate_04", "Betacoronavirus", "Pangolin", "2019" },
                { "isolate_05", "Betacoronavirus", "Bovine", "1998" }, { "isolate_06", "Betacoronavirus", "Rodent", "2006" },
                { "isolate_07", "Betacoronavirus", "Human", "2020" }, { "isolate_08", "Alphacoronavirus", "Feline", "2001" },
                { "isolate_09", "Alphacoronavirus", "Swine", "2010" }, { "isolate_10", "Alphacoronavirus", "Bat", "2008" },
                { "isolate_11", "Alphacoronavirus", "Canine", "2004" }, { "isolate_12", "Gammacoronavirus", "Avian", "1996" },
                { "isolate_13", "Gammacoronavirus", "Swine", "2017" } };
        final java.util.Set<Integer> with_genus = new java.util.HashSet<Integer>( java.util.Arrays.asList( 0, 1, 7, 11 ) );
        final PhylogenyNode[] tips = new PhylogenyNode[ rows.length ];
        for( int i = 0; i < rows.length; ++i ) {
            tips[ i ] = leaf( rows[ i ][ 0 ] );
            if ( !sparse || with_genus.contains( i ) ) {
                cat( tips[ i ], "vipr:Genus", rows[ i ][ 1 ] );
            }
            cat( tips[ i ], "vipr:Host", rows[ i ][ 2 ] );
            num( tips[ i ], "vipr:Year", rows[ i ][ 3 ] );
        }
        final PhylogenyNode root = clade( 0,
                                          clade( 0.08, clade( 0.03, tips[ 0 ], tips[ 1 ], tips[ 2 ], tips[ 3 ] ),
                                                 clade( 0.04, tips[ 4 ], tips[ 5 ], tips[ 6 ] ) ),
                                          clade( 0.06, clade( 0.05, tips[ 7 ], tips[ 8 ], tips[ 9 ], tips[ 10 ] ),
                                                 clade( 0.07, tips[ 11 ], tips[ 12 ] ) ) );
        if ( sparse ) {
            return tree( root, "Color by: a sparse rank is not first (demo)",
                         "The same 13 synthetic coronavirus isolates as color-by-rank-priority.xml, with vipr:Genus on "
                                 + "4 tips only. A rank field on fewer than two thirds of the tips is sparse and takes its "
                                 + "usual low place, so the tree opens colored by host; genus is offered below Host and "
                                 + "Year." );
        }
        return tree( root, "Color by: a taxonomic rank comes first (demo)",
                     "Synthetic coronavirus isolates: each tip has a vipr:Genus (3 genera), a vipr:Host (10 hosts) and "
                             + "a numeric vipr:Year. By score alone Host would open the tree (more values, spread more "
                             + "evenly); a taxonomic rank above species is offered first, so the tree opens colored by "
                             + "genus. Below the genus the usual order: Host, then Year. 13 tips." );
    }

    // ----- "Metadata Columns": several metadata fields of the four supported kinds so the tool can render a color strip
    //       (categorical), a heat map / bar (numeric) and a text column side by side. Load -> Tools > Annotation Fields.
    private static Phylogeny annotationColumnsTree() {
        final PhylogenyNode[] tips = {
                annotated( "isolate_01", "Human", "2.3.4.4b", "HA", 7.8 ),
                annotated( "isolate_02", "Avian", "2.3.4.4b", "HA", 6.1 ),
                annotated( "isolate_03", "Avian", "2.3.2.1c", "NA", 3.4 ),
                annotated( "isolate_04", "Swine", "1A.3.3.2", "HA", 5.9 ),
                annotated( "isolate_05", "Human", "2.3.4.4b", "PB2", 8.6 ),
                annotated( "isolate_06", "Swine", "1A.3.3.2", "NA", 2.2 ),
                annotated( "isolate_07", "Avian", "2.3.2.1c", "HA", 4.7 ),
                annotated( "isolate_08", "Human", "2.3.4.4b", "PB2", 9.1 ),
                annotated( "isolate_09", "Equine", "Fc1", "HA", 1.5 ),
                annotated( "isolate_10", "Avian", "2.3.4.4b", "NA", 6.8 ) };
        final PhylogenyNode root = clade( 0, clade( 0.05, tips[ 0 ], tips[ 1 ], tips[ 4 ], tips[ 7 ] ),
                                          clade( 0.05, clade( 0.03, tips[ 2 ], tips[ 6 ], tips[ 9 ] ),
                                                 clade( 0.03, tips[ 3 ], tips[ 5 ], tips[ 8 ] ) ) );
        return tree( root, "Metadata columns (demo)",
                     "Synthetic tree with four kinds of metadata per tip: 'host' and 'segment' (categorical), "
                             + "'viral_load' (numeric) and 'clade' (text). Try Tools > Metadata Fields to render "
                             + "them as tip-aligned color-strip, heat-map/bar and text columns." );
    }

    private static PhylogenyNode annotated( final String name, final String host, final String clade,
                                            final String segment, final double viral_load ) {
        final PhylogenyNode n = leaf( name );
        cat( n, "data:host", host );
        cat( n, "data:segment", segment );
        cat( n, "data:clade", clade ); // free-text label -> text column
        num( n, "data:viral_load", Double.toString( viral_load ) );
        return n;
    }

    // ----- "Properties in labels": tips carrying SIX properties each -- the case that makes a tip label unreadable
    //       when every property is appended to it. The chooser gives each field ONE role: two stay in the label
    //       (the accession and the passage history, which belong beside the name) and four become tip-aligned
    //       columns. Load -> Tools > Annotation Fields.
    private static Phylogeny labelPropertiesTree() {
        final PhylogenyNode[] tips = {
                isolate( "A/Vietnam/1203/2004", "EPI1731", "Human", "Viet Nam", "2.3.4.4b", "E3", 2004 ),
                isolate( "A/HongKong/156/1997", "EPI0885", "Human", "China", "2.3.2.1c", "E2", 1997 ),
                isolate( "A/duck/Hunan/795/2002", "EPI1442", "Avian", "China", "2.3.2.1c", "E1", 2002 ),
                isolate( "A/chicken/Egypt/07/2010", "EPI2984", "Avian", "Egypt", "2.2.1", "E4", 2010 ),
                isolate( "A/swine/Iowa/15/1930", "EPI0112", "Swine", "USA", "1A.3.3.2", "MDCK1", 1930 ),
                isolate( "A/turkey/Ontario/6118/1968", "EPI0671", "Avian", "Canada", "2.2.1", "E2", 1968 ),
                isolate( "A/equine/Prague/1/1956", "EPI0334", "Equine", "Czechia", "Fc1", "E5", 1956 ),
                isolate( "A/mallard/Alberta/24/2001", "EPI1390", "Avian", "Canada", "2.3.4.4b", "E1", 2001 ) };
        final PhylogenyNode root = clade( 0, clade( 0.05, tips[ 0 ], tips[ 1 ], tips[ 2 ], tips[ 3 ] ),
                                          clade( 0.05, clade( 0.03, tips[ 4 ], tips[ 6 ] ),
                                                 clade( 0.03, tips[ 5 ], tips[ 7 ] ) ) );
        return tree( root, "Metadata in labels (demo)",
                     "Synthetic tree whose tips each carry SIX metadata fields: 'accession' (a different value on every "
                             + "tip), 'host', 'country', 'clade', 'passage' and 'year'. Showing all six in the tip "
                             + "label makes it unreadable, so give each field ONE role in Tools > Metadata Fields: "
                             + "keep 'accession' and 'passage' in the label, render 'host', 'country' and 'clade' as "
                             + "color-strip columns and 'year' as a heat map -- and use the up/down buttons to set "
                             + "the order the label reads in. Note that 'accession' is offered for the LABEL even "
                             + "though it has a different value on every tip, which makes it useless as a color." );
    }

    private static PhylogenyNode isolate( final String name, final String accession, final String host,
                                          final String country, final String clade, final String passage,
                                          final int year ) {
        final PhylogenyNode n = leaf( name );
        cat( n, "data:accession", accession );
        cat( n, "data:host", host );
        cat( n, "data:country", country );
        cat( n, "data:clade", clade );
        cat( n, "data:passage", passage );
        num( n, "data:year", Integer.toString( year ) );
        return n;
    }

    // ----- "Symbol columns": tips carry a BINARY flag (yes / no / untested) plus a categorical host, so a SYMBOL
    //       annotation column renders filled / hollow / nothing marks -- a presence/absence (binary) mark column.
    private static Phylogeny symbolColumnsTree() {
        final PhylogenyNode[] tips = {
                symbolTip( "isolate_01", "yes", "Human" ),
                symbolTip( "isolate_02", "no", "Avian" ),
                symbolTip( "isolate_03", "yes", "Avian" ),
                symbolTip( "isolate_04", null, "Swine" ),   // untested -> nothing is drawn for this tip
                symbolTip( "isolate_05", "yes", "Human" ),
                symbolTip( "isolate_06", "no", "Swine" ),
                symbolTip( "isolate_07", "no", "Avian" ),
                symbolTip( "isolate_08", "yes", "Equine" ) };
        final PhylogenyNode root = clade( 0, clade( 0.05, tips[ 0 ], tips[ 1 ], tips[ 2 ], tips[ 3 ] ),
                                          clade( 0.05, tips[ 4 ], tips[ 5 ], tips[ 6 ], tips[ 7 ] ) );
        return tree( root, "Symbol columns (demo)",
                     "Synthetic tree whose tips carry a binary 'resistant' flag (yes / no / untested) and a "
                             + "categorical 'host'. Try Tools > Metadata Fields and pick the 'Symbol' render "
                             + "type: a present value draws a filled mark, an explicit 'no' a hollow mark, and an "
                             + "untested tip nothing -- a presence/absence (binary) mark column. A many-valued "
                             + "categorical field ('host') becomes distinct colored marks." );
    }

    private static PhylogenyNode symbolTip( final String name, final String resistant, final String host ) {
        final PhylogenyNode n = leaf( name );
        if ( resistant != null ) {
            cat( n, "data:resistant", resistant );
        }
        cat( n, "data:host", host );
        return n;
    }

    // ----- "Stacked bar columns": metagenomic samples whose tips carry read counts for three bacterial phyla. Setting
    //       all three to "Stacked bar" MERGES them into one segmented bar per tip (segment length = read count, so the
    //       bar's total length shows sequencing depth AND its segments show composition); a normalized bar fills the
    //       width and shows pure proportion. Load -> Tools > Annotation Fields. (Compositional / proportional data.)
    private static Phylogeny stackedBarColumnsTree() {
        final PhylogenyNode[] tips = {
                sample( "gut_01", 820, 140, 40 ),
                sample( "gut_02", 610, 300, 90 ),
                sample( "gut_03", 450, 380, 170 ),
                sample( "oral_01", 300, 250, 1450 ), // a much larger total -> its absolute bar fills the column width
                sample( "oral_02", 260, 210, 980 ),
                sample( "skin_01", 900, 60, 40 ),
                sample( "skin_02", 780, 120, 100 ),
                sample( "soil_01", 200, 700, 300 ),
                sample( "soil_02", 150, 640, 210 ),
                sample( "water_01", 120, 400, 480 ) };
        final PhylogenyNode root = clade( 0, clade( 0.05, tips[ 0 ], tips[ 1 ], tips[ 2 ] ),
                                          clade( 0.05, clade( 0.03, tips[ 3 ], tips[ 4 ] ),
                                                 clade( 0.03, tips[ 5 ], tips[ 6 ] ) ),
                                          clade( 0.05, tips[ 7 ], tips[ 8 ], tips[ 9 ] ) );
        return tree( root, "Stacked bar columns (demo)",
                     "Synthetic metagenomic-sample tree: each tip carries read counts for three bacterial phyla "
                             + "('firmicutes', 'bacteroidetes', 'proteobacteria'). Try Tools > Metadata Fields, set "
                             + "all three to 'Stacked bar' -- they merge into one segmented bar per tip (segment length "
                             + "= the read count, so the bar's total length shows sequencing depth AND its segments show "
                             + "composition). Tick 'Normalize stacked bars to 100%' for pure proportional composition." );
    }

    private static PhylogenyNode sample( final String name, final int firmicutes, final int bacteroidetes,
                                         final int proteobacteria ) {
        final PhylogenyNode n = leaf( name );
        num( n, "data:firmicutes", Integer.toString( firmicutes ) );
        num( n, "data:bacteroidetes", Integer.toString( bacteroidetes ) );
        num( n, "data:proteobacteria", Integer.toString( proteobacteria ) );
        return n;
    }

    // ----- "Colorize Subtrees / Clade Bands by Taxonomic Rank": a mammal tree where each ORDER's clade root carries an
    //       in-tree rank annotation, so colorizing by 'order' works fully OFFLINE (no NCBI lookup needed for the demo).
    private static Phylogeny colorizeByRankTree() throws PhyloXmlDataFormatException {
        // Each TIP carries its OWN 'order' taxonomy (self-resolvable), so the tool colorizes OFFLINE with no
        // "resolve online?" prompt -- the species name is kept as the node name for identification.
        final PhylogenyNode carnivora = clade( 0.08,
                                               orderTip( "Felis catus", "Carnivora" ),
                                               orderTip( "Panthera leo", "Carnivora" ),
                                               orderTip( "Canis lupus", "Carnivora" ) );
        // DELIBERATELY WRONG internal annotation on the cats' clade root: because each cat tip carries its OWN
        // order, that self-identity is authoritative and the mis-annotation is IGNORED (the cats stay Carnivora) --
        // an illustration that a tip's own taxonomy wins over a wrong/partial internal-node annotation.
        taxon( carnivora, "Rodentia", "order" );
        final PhylogenyNode rodentia = clade( 0.09,
                                              orderTip( "Mus musculus", "Rodentia" ),
                                              orderTip( "Rattus norvegicus", "Rodentia" ) );
        final PhylogenyNode primates = clade( 0.07,
                                              orderTip( "Homo sapiens", "Primates" ),
                                              orderTip( "Pan troglodytes", "Primates" ),
                                              orderTip( "Macaca mulatta", "Primates" ) );
        final PhylogenyNode root = clade( 0, clade( 0.04, carnivora, rodentia ), primates );
        return tree( root, "Colorize by taxonomic rank (demo)",
                     "Synthetic mammal tree. Each TIP carries its order as an in-tree rank annotation (the species "
                             + "is the node name), so Tools > Colorize Subtrees via Taxonomic Rank -- and Annotate "
                             + "Clades by Rank -- work at 'order' (Carnivora, Rodentia, Primates) with NO online "
                             + "lookup. The Carnivora clade root is deliberately MIS-annotated 'Rodentia' to show "
                             + "that a tip's own identity wins over a wrong/partial internal annotation." );
    }

    // ----- "Clades by rank, the joint rules" (Christian, 2026-10-19, decided for Archaeopteryx.js and ported here):
    //       a rank field is read in ANY namespace (vipr:Genus here, as BV-BRC writes it); a tip the tree places at no
    //       taxon does NOT vote (Andes virus is swept into the Orthohantavirus clade); a tip under an annotated node
    //       takes the node's word (La Crosse virus); an internal annotation a tip contradicts is REPORTED, never
    //       corrected (the "Phlebovirus" node against Uukuniemi's own Uukuvirus); strain is no rank (vipr:Strain is a
    //       field), and a clade / lineage scheme of the file's own (repseq:Lineage_L1) is offered under its spelling.
    private static Phylogeny rankNoVoteTree() throws PhyloXmlDataFormatException {
        final PhylogenyNode orthobunya = clade( 0.05,
                                                genusTip( "Bunyamwera virus", "Orthobunyavirus", "BUNV", "L1" ),
                                                genusTip( "Batai virus", "Orthobunyavirus", "BATV", "L1" ),
                                                leaf( "La Crosse virus" ) ); // nothing of its own: the node's word
        taxon( orthobunya, "Orthobunyavirus", "genus" );
        final PhylogenyNode hanta = clade( 0.06,
                                           clade( 0.02, genusTip( "Hantaan virus", "Orthohantavirus", "HTNV", "L2" ),
                                                  genusTip( "Sin Nombre virus", "Orthohantavirus", "SNV", "L2" ) ),
                                           clade( 0.02, leaf( "Andes virus" ), // nothing, no annotated ancestor: no vote
                                                  genusTip( "Puumala virus", "Orthohantavirus", "PUUV", "L3" ) ),
                                           genusTip( "Tula virus", "Orthohantavirus", "TULV", "L3" ) );
        final PhylogenyNode phlebo = clade( 0.05,
                                            clade( 0.02, genusTip( "Rift Valley fever virus", "Phlebovirus", "RVFV", "L1" ),
                                                   genusTip( "Toscana virus", "Phlebovirus", "TOSV", "L1" ) ),
                                            genusTip( "Uukuniemi virus", "Uukuvirus", "UUKV", "L3" ) ); // contradicts the node
        taxon( phlebo, "Phlebovirus", "genus" );
        final PhylogenyNode root = clade( 0, clade( 0.03, orthobunya, hanta ), phlebo );
        return tree( root, "Clades by rank, the joint rules (demo)",
                     "Synthetic bunyavirus tree for Tools > Annotate Clades by Rank / Colorize Subtrees via Taxonomic "
                             + "Rank at 'genus', from the tree alone. The genus lives in a vipr:Genus FIELD (as BV-BRC "
                             + "writes it) and is read in any namespace. Andes virus carries nothing and does not vote: "
                             + "it is swept into the Orthohantavirus clade. La Crosse virus carries nothing but sits "
                             + "under a node annotated Orthobunyavirus and takes it. The node annotated Phlebovirus is "
                             + "contradicted by Uukuniemi virus's own Uukuvirus: reported, never corrected. vipr:Strain "
                             + "is a field, not a rank; repseq:Lineage_L1 is a scheme of the file's own, offered under "
                             + "its spelling. 4 clades at genus; 11 tips, 10 placed." );
    }

    // ----- "Shaded clade boxes" (Christian, 2026-10-31): the boxes' own legend beside the Color-by legend, the names
    //       beside each box instead of a legend, and the boxes in the UNROOTED layout as sectors of each clade's
    //       wedge. 22 coronaviruses in 5 genera (a vipr:Genus field) with a vipr:Host field to colour by; the four
    //       deltacoronaviruses sit on ZERO-length branches (one point in the tree), whose wedge must still reach past
    //       their labels. Opens unrooted, the boxes named, coloured by host.
    private static Phylogeny cladeBoxesTree() {
        final PhylogenyNode alpha = clade( 0.30,
                                           clade( 0.10, boxTip( "Human coronavirus 229E", "Alphacoronavirus", "Human", 0.12 ),
                                                  boxTip( "Bat coronavirus HKU10", "Alphacoronavirus", "Bat", 0.15 ),
                                                  boxTip( "Human coronavirus NL63", "Alphacoronavirus", "Human", 0.18 ) ),
                                           clade( 0.12, boxTip( "Porcine epidemic diarrhea virus", "Alphacoronavirus", "Pig", 0.16 ),
                                                  clade( 0.06, boxTip( "Transmissible gastroenteritis virus", "Alphacoronavirus", "Pig", 0.05 ),
                                                         boxTip( "Feline coronavirus", "Alphacoronavirus", "Cat", 0.06 ) ) ) );
        final PhylogenyNode beta = clade( 0.28,
                                          clade( 0.14, clade( 0.08, boxTip( "SARS coronavirus", "Betacoronavirus", "Human", 0.05 ),
                                                              clade( 0.03, boxTip( "SARS coronavirus 2", "Betacoronavirus", "Human", 0.02 ),
                                                                     boxTip( "Bat coronavirus RaTG13", "Betacoronavirus", "Bat", 0.02 ) ) ),
                                                 clade( 0.12, boxTip( "MERS coronavirus (human)", "Betacoronavirus", "Human", 0.01 ),
                                                        boxTip( "MERS coronavirus (camel)", "Betacoronavirus", "Camel", 0.01 ) ) ),
                                          clade( 0.10, clade( 0.06, boxTip( "Human coronavirus OC43", "Betacoronavirus", "Human", 0.07 ),
                                                              boxTip( "Murine hepatitis virus", "Betacoronavirus", "Mouse", 0.09 ) ),
                                                 boxTip( "Human coronavirus HKU1", "Betacoronavirus", "Human", 0.14 ) ) );
        final PhylogenyNode gamma = clade( 0.32,
                                           clade( 0.10, boxTip( "Avian infectious bronchitis virus", "Gammacoronavirus", "Chicken", 0.04 ),
                                                  boxTip( "Turkey coronavirus", "Gammacoronavirus", "Turkey", 0.05 ) ),
                                           boxTip( "Beluga whale coronavirus SW1", "Gammacoronavirus", "Whale", 0.25 ) );
        final PhylogenyNode delta = clade( 0.30, // identical sequences: every tip ON the clade's root
                                           boxTip( "Porcine deltacoronavirus", "Deltacoronavirus", "Pig", 0.0 ),
                                           boxTip( "Bulbul coronavirus HKU11", "Deltacoronavirus", "Bird", 0.0 ),
                                           boxTip( "Munia coronavirus HKU13", "Deltacoronavirus", "Bird", 0.0 ),
                                           boxTip( "Night heron coronavirus HKU19", "Deltacoronavirus", "Bird", 0.0 ) );
        final PhylogenyNode leto = boxTip( "Microhyla letovirus 1", "Alphaletovirus", "Frog", 0.9 );
        final PhylogenyNode root = clade( 0, clade( 0.2, clade( 0.08, alpha, beta ), clade( 0.10, gamma, delta ) ), leto );
        // a genome length to size the tips by (Size by), a little over each genus's typical length
        final Map<String, Double> kb = new HashMap<String, Double>();
        kb.put( "Alphacoronavirus", 27.2 );
        kb.put( "Betacoronavirus", 29.8 );
        kb.put( "Gammacoronavirus", 27.5 );
        kb.put( "Deltacoronavirus", 25.3 );
        kb.put( "Alphaletovirus", 22.3 );
        int k = 0;
        for( final PhylogenyNode tip : root.getAllExternalDescendants() ) {
            final String genus = tip.getNodeData().getProperties().getProperties( "vipr:Genus" ).get( 0 ).getValue();
            num( tip, "vipr:Genome_kb", String.format( Locale.ROOT, "%.1f", kb.get( genus ) + ( 0.1 * ( k++ % 9 ) ) ) );
        }
        final Phylogeny phy = tree( root, "Shaded clade boxes (demo)",
                                    "Synthetic coronavirus tree: 22 tips in 5 genera (a vipr:Genus field), coloured by "
                                            + "host (vipr:Host). Opens UNROOTED with Annotate Clades by Rank at genus "
                                            + "as shaded boxes, each named beside its box: every clade is a sector of "
                                            + "its own wedge, out past its tips' labels. The four deltacoronaviruses "
                                            + "sit on zero-length branches (one point), and their sector still covers "
                                            + "their labels. Rectangular and circular name the boxes the same way; "
                                            + "\"named in the legend\" in the dialog gives the boxes a legend of their own, "
                                            + "beside the Color-by legend." );
        figure( phy, "v1;layout=UNROOTED;colorby=vipr:Host;clademode=BOXES;cladeskip=true;cladelevels=genus~VERTICAL;"
                + "cladenames=labels" );
        return phy;
    }

    // ----- The twin of "Shaded clade boxes": a name the rectangular layout REFUSES. 150 picornaviruses in 13 genera,
    //       6 of them a single tip, some side by side. At any window under ~2,000 px tall a one-tip box is shorter than
    //       a line of text, and its name would sit on its neighbours': it carries none. The circular and unrooted
    //       layouts place the names largest clade first: unrooted moves a name outward along its spoke where it
    //       would touch another, circular leaves it out. Opens rectangular, the boxes named, coloured by host.
    private static Phylogeny cladeBoxesCrowdedTree() {
        // one-tip genera side by side (two, then three): their names meet at the wedges' mouths in the unrooted layout
        final Object[][] genera = { { "Enterovirus", 40, "Human|Chimpanzee" }, { "Hepatovirus", 1, "Human" },
                { "Parechovirus", 1, "Human" }, { "Kobuvirus", 18, "Cattle|Pig|Human" }, { "Aphthovirus", 22, "Cattle|Pig" },
                { "Cardiovirus", 1, "Mouse" }, { "Senecavirus", 1, "Pig" }, { "Tremovirus", 1, "Bird" },
                { "Sapelovirus", 15, "Pig|Bird" }, { "Teschovirus", 20, "Pig" }, { "Avihepatovirus", 12, "Duck" },
                { "Cosavirus", 1, "Human" }, { "Salivirus", 17, "Human" } };
        final Random rnd = new Random( 20261031L );
        PhylogenyNode spine = null; // a ladder of genera, the first nearest the root
        for( int i = genera.length - 1; i >= 0; --i ) {
            final String genus = ( String ) genera[ i ][ 0 ];
            final int n = ( Integer ) genera[ i ][ 1 ];
            final String[] hosts = ( ( String ) genera[ i ][ 2 ] ).split( "\\|" );
            final PhylogenyNode g;
            if ( n == 1 ) {
                g = boxTip( genus.substring( 0, genus.length() - 5 ) + "virus A", genus, hosts[ 0 ], 0.35 );
            }
            else {
                final List<PhylogenyNode> tips = new ArrayList<PhylogenyNode>();
                for( int k = 1; k <= n; ++k ) {
                    tips.add( boxTip( String.format( Locale.ROOT, "%s isolate %02d", genus, k ), genus,
                                      hosts[ rnd.nextInt( hosts.length ) ], 0.02 + ( 0.01 * rnd.nextInt( 8 ) ) ) );
                }
                g = randomClade( tips, rnd );
                g.setDistanceToParent( 0.25 );
            }
            spine = ( spine == null ) ? g : clade( 0.05, g, spine );
        }
        spine.setDistanceToParent( 0 );
        final Phylogeny phy = tree( spine, "Shaded clade boxes, crowded (demo)",
                                    "The twin of the shaded-clade-boxes demo: 150 picornaviruses in 13 genera (a "
                                            + "vipr:Genus field), 6 of them a single tip, some side by side, coloured by "
                                            + "host (vipr:Host). Opens "
                                            + "rectangular with Annotate Clades by Rank at genus as shaded boxes, each "
                                            + "named beside its box -- except a box too short for its name, which "
                                            + "would sit on its neighbours': the 6 one-tip genera carry no name in "
                                            + "any window under ~2,000 px tall; point at such a box and a card names it. "
                                            + "Circular and unrooted leave out the names of the clades too narrow for "
                                            + "them in the same way." );
        figure( phy, "v1;layout=RECTANGULAR;colorby=vipr:Host;clademode=BOXES;cladeskip=true;cladelevels=genus~VERTICAL;"
                + "cladenames=labels" );
        return phy;
    }

    /** A clade over {@code tips} by joining random neighbours (keeps their order, so the genus stays contiguous). */
    private static PhylogenyNode randomClade( final List<PhylogenyNode> tips, final Random rnd ) {
        final List<PhylogenyNode> work = new ArrayList<PhylogenyNode>( tips );
        while ( work.size() > 1 ) {
            final int i = rnd.nextInt( work.size() - 1 );
            work.set( i, clade( 0.01 + ( 0.01 * rnd.nextInt( 6 ) ), work.get( i ), work.remove( i + 1 ) ) );
        }
        return work.get( 0 );
    }

    /** A tip with its genus in a vipr:Genus field and, when given, its host in vipr:Host. */
    private static PhylogenyNode boxTip( final String name, final String genus, final String host, final double length ) {
        final PhylogenyNode n = leaf( name );
        n.setDistanceToParent( length );
        cat( n, "vipr:Genus", genus );
        if ( host != null ) {
            cat( n, "vipr:Host", host );
        }
        return n;
    }

    // ----- "A saved figure wins" and its twin. A small Src-family kinase tree carrying the data that switches
    //       displays on when a tree opens: support values, duplications, branch colours and widths (on the
    //       first tip, which is where the colour and width guesses look), a domain architecture and an aligned
    //       sequence on every tip. The demo's saved figure turns each of them off and asks for an aligned phylogram,
    //       and the tree opens exactly that way; the twin is the same tree without a figure, where each is guessed.

    /** The saved-figure demo's figure: every setting the load-time guesses would otherwise decide, each the other way. */
    public static final String SAVED_FIGURE = "v1;layout=RECTANGULAR;displaytype=ALIGNED_PHYLOGRAM;"
            + "show.WRITE_CONFIDENCE_VALUES=false;show.WRITE_EVENTS=false;show.USE_STYLE=false;show.WIDTH_BRANCHES=false;"
            + "show.SHOW_DOMAIN_ARCHITECTURES=false;show.SHOW_MSA=false";

    private static Phylogeny savedFigureTree( final boolean with_figure ) {
        final String base = "MGSNKSKPKDASQRRRSLEPAENVHGAGGA"; // 30 columns
        final PhylogenyNode src_h = savedFigureTip( "SRC_HUMAN", 0.04, base );
        final PhylogenyNode src_m = savedFigureTip( "SRC_MOUSE", 0.05, sub( base, 7, 'R' ) );
        final PhylogenyNode yes_h = savedFigureTip( "YES_HUMAN", 0.06, sub( sub( base, 3, 'T' ), 18, 'D' ) );
        final PhylogenyNode yes_m = savedFigureTip( "YES_MOUSE", 0.07, sub( sub( base, 3, 'T' ), 19, 'K' ) );
        final PhylogenyNode fyn_h = savedFigureTip( "FYN_HUMAN", 0.05, sub( sub( base, 10, '-' ), 22, 'S' ) );
        final PhylogenyNode fyn_m = savedFigureTip( "FYN_MOUSE", 0.06, sub( sub( base, 10, '-' ), 25, 'T' ) );
        final PhylogenyNode abl_h = savedFigureTip( "ABL1_HUMAN", 0.18, sub( sub( base, 1, 'L' ), 14, 'E' ) );
        final PhylogenyNode abl_d = savedFigureTip( "ABL_DROME", 0.31, sub( sub( sub( base, 1, 'L' ), 14, 'E' ), 27, 'N' ) );
        final PhylogenyNode src = savedFigureSplit( 0.03, 97, false, src_h, src_m );
        final PhylogenyNode yes = savedFigureSplit( 0.04, 99, false, yes_h, yes_m );
        final PhylogenyNode fyn = savedFigureSplit( 0.05, 100, false, fyn_h, fyn_m );
        final PhylogenyNode src_yes = savedFigureSplit( 0.06, 84, true, src, yes );
        final PhylogenyNode src_fam = savedFigureSplit( 0.12, 76, true, src_yes, fyn );
        final PhylogenyNode abl = savedFigureSplit( 0.20, 100, false, abl_h, abl_d );
        // the Src clade drawn heavier and in colour: the guesses look at the FIRST tip's branch
        final BranchColor red = new BranchColor( new Color( 0xC0, 0x39, 0x2B ) );
        for( final PhylogenyNode n : new PhylogenyNode[] { src_h, src_m, src } ) {
            n.getBranchData().setBranchColor( red );
            n.getBranchData().setBranchWidth( new BranchWidth( 3 ) );
        }
        final Phylogeny phy;
        if ( with_figure ) {
            phy = tree( clade( 0, src_fam, abl ), "Saved figure wins (demo)",
                        "A small Src-family kinase tree (synthetic sequences) carrying the data that switches displays "
                                + "on when a tree opens: support values, duplications, branch colours and widths, a domain "
                                + "architecture and an aligned sequence on every tip. Its saved figure turns each of "
                                + "them off and asks for an aligned phylogram, and the tree opens exactly that way: what "
                                + "a saved figure names wins over what the data would switch on. The twin, "
                                + "saved-figure-none.xml, is the same tree without a figure." );
            figure( phy, SAVED_FIGURE );
        }
        else {
            phy = tree( clade( 0, src_fam, abl ), "Saved figure wins: none (demo)",
                        "The twin of saved-figure.xml: the same tree without a saved figure. It opens with the "
                                + "support values, the duplications, the branch colours and widths and the domain "
                                + "architectures switched on, in the phylogram type your preference names -- and "
                                + "WITHOUT its alignment: the \"Sequence Alignment\" checkbox is offered, unticked, "
                                + "for a figure to name or a click to switch on." );
        }
        return phy;
    }

    /** A tip of the saved-figure demos: an SH3-SH2-kinase architecture and an aligned sequence on one record. */
    private static PhylogenyNode savedFigureTip( final String name, final double bl, final String aligned ) {
        final PhylogenyNode n = domainLeaf( name, bl, 536, dom( "SH3", 84, 145 ), dom( "SH2", 151, 248 ),
                                            dom( "Pkinase", 270, 519 ) );
        final Sequence seq = n.getNodeData().getSequence();
        seq.setMolecularSequence( aligned );
        seq.setMolecularSequenceAligned( true );
        return n;
    }

    /** An internal node of the saved-figure demos: its support, and a duplication or a speciation. */
    private static PhylogenyNode savedFigureSplit( final double bl, final int support, final boolean duplication,
                                                   final PhylogenyNode a, final PhylogenyNode b ) {
        final PhylogenyNode n = clade( bl, a, b );
        n.getBranchData().addConfidence( new Confidence( support, "bootstrap" ) );
        n.getNodeData().setEvent( duplication ? new Event( 1, 0, 0 ) : new Event( 0, 1, 0 ) );
        return n;
    }

    /** The radial crowding demos open with Shorten Labels OFF: their names ("lineage_1" ... "lineage_96") would
     *  shorten to "1" ... "96" (the prefix every tip shares is dropped), and crowd nowhere -- the very thing they show,
     *  and the counts their descriptions quote. */
    private static Phylogeny fullNames( final Phylogeny phy ) {
        figure( phy, "v1;show.SHORTEN_LABELS=false" );
        return phy;
    }

    // ----- Shaded boxes WITH a bracket column (Christian, 2026-11-04, "go, box + two"): 24 carnivores in 12 genera and
    //       5 families (ncbi:genus / ncbi:family fields), the genera as shaded boxes named in the legend, the families
    //       as brackets past the tip labels -- the published look of a highlighted clade with the bracket that groups
    //       it. Five genera are a single tip: they get their wash (a box never skips) while a one-tip family would get
    //       no bracket. Opens rectangular. The same dialog draws the boxes with a bracket at their OWN rank, which then
    //       names each box.
    private static Phylogeny cladeBoxesWithBracketsTree() {
        final PhylogenyNode felidae = clade( 0.20,
                                             clade( 0.08, clade( 0.03, carnivoreTip( "Panthera leo", "Panthera", "Felidae", 0.04 ),
                                                                 carnivoreTip( "Panthera tigris", "Panthera", "Felidae", 0.05 ) ),
                                                    clade( 0.02, carnivoreTip( "Panthera pardus", "Panthera", "Felidae", 0.05 ),
                                                           carnivoreTip( "Panthera onca", "Panthera", "Felidae", 0.06 ) ) ),
                                             clade( 0.06, clade( 0.04, carnivoreTip( "Felis catus", "Felis", "Felidae", 0.02 ),
                                                                 carnivoreTip( "Felis silvestris", "Felis", "Felidae", 0.02 ) ),
                                                    clade( 0.05, carnivoreTip( "Lynx lynx", "Lynx", "Felidae", 0.03 ),
                                                           carnivoreTip( "Lynx rufus", "Lynx", "Felidae", 0.04 ) ) ) );
        final PhylogenyNode canidae = clade( 0.18,
                                             clade( 0.07, clade( 0.03, carnivoreTip( "Canis lupus", "Canis", "Canidae", 0.02 ),
                                                                 carnivoreTip( "Canis latrans", "Canis", "Canidae", 0.03 ) ),
                                                    carnivoreTip( "Canis aureus", "Canis", "Canidae", 0.05 ) ),
                                             clade( 0.09, carnivoreTip( "Vulpes vulpes", "Vulpes", "Canidae", 0.04 ),
                                                    carnivoreTip( "Vulpes lagopus", "Vulpes", "Canidae", 0.05 ) ) );
        final PhylogenyNode ursidae = clade( 0.12,
                                             clade( 0.05, clade( 0.02, carnivoreTip( "Ursus arctos", "Ursus", "Ursidae", 0.02 ),
                                                                 carnivoreTip( "Ursus maritimus", "Ursus", "Ursidae", 0.01 ) ),
                                                    carnivoreTip( "Ursus americanus", "Ursus", "Ursidae", 0.04 ) ),
                                             carnivoreTip( "Ailuropoda melanoleuca", "Ailuropoda", "Ursidae", 0.11 ) );
        final PhylogenyNode mustelidae = clade( 0.10,
                                                clade( 0.06, clade( 0.03, carnivoreTip( "Mustela erminea", "Mustela", "Mustelidae", 0.03 ),
                                                                    carnivoreTip( "Mustela nivalis", "Mustela", "Mustelidae", 0.03 ) ),
                                                       carnivoreTip( "Mustela putorius", "Mustela", "Mustelidae", 0.05 ) ),
                                                clade( 0.04, carnivoreTip( "Lutra lutra", "Lutra", "Mustelidae", 0.08 ),
                                                       carnivoreTip( "Meles meles", "Meles", "Mustelidae", 0.09 ) ) );
        final PhylogenyNode phocidae = clade( 0.14, carnivoreTip( "Phoca vitulina", "Phoca", "Phocidae", 0.05 ),
                                              carnivoreTip( "Halichoerus grypus", "Halichoerus", "Phocidae", 0.05 ) );
        final PhylogenyNode caniformia = clade( 0.06, canidae, clade( 0.05, ursidae, clade( 0.04, phocidae, mustelidae ) ) );
        final PhylogenyNode root = clade( 0, felidae, caniformia );
        final Phylogeny phy = tree( root, "Shaded clade boxes with brackets (demo)",
                                    "Synthetic carnivore tree: 24 tips in 12 genera and 5 families (ncbi:genus and "
                                            + "ncbi:family fields). Opens RECTANGULAR with Annotate Clades by Rank drawing "
                                            + "two kinds of mark at once: the genera as shaded boxes, named in the legend, "
                                            + "and the families as brackets past the tip labels -- a highlighted clade with "
                                            + "the bracket that groups it. Five genera are a single tip and keep their wash "
                                            + "(a box is never skipped). In the dialog, pick Shaded boxes for the main rank "
                                            + "and a family level under the additional levels, drawn as brackets; pick genus "
                                            + "there instead and each bracket names its box." );
        figure( phy, "v1;layout=RECTANGULAR;clademode=BRACKETS;cladeskip=true;"
                + "cladelevels=genus~VERTICAL~BOXES|family~VERTICAL~BRACKETS;cladenames=legend" );
        return phy;
    }

    /** A carnivore tip carrying its genus and family as ncbi: fields (the ranks the clade marks read offline). */
    private static PhylogenyNode carnivoreTip( final String name, final String genus, final String family,
                                               final double length ) {
        final PhylogenyNode n = leaf( name );
        n.setDistanceToParent( length );
        cat( n, "ncbi:genus", genus );
        cat( n, "ncbi:family", family );
        return n;
    }

    /** Stores a saved figure (FigureSpec's {@code aptx:figure} text) on the tree, as a save from the window would --
     *  beside any other tree-level property it carries. */
    /** Opens with its alignment track: a tree opens WITHOUT it unless its saved figure names it (Christian,
     *  2026-12-04), and these demos are about the track. */
    private static Phylogeny alignmentShown( final Phylogeny phy ) {
        figure( phy, "v1;show.SHOW_MSA=true" );
        return phy;
    }

    private static void figure( final Phylogeny phy, final String spec ) {
        if ( phy.getProperties() == null ) {
            phy.setProperties( new PropertiesList() );
        }
        phy.getProperties().addProperty( new Property( "aptx:figure", spec, "", TEXT, AppliesTo.PHYLOGENY ) );
    }

    /** A tip whose genus is a vipr:Genus FIELD, with a strain field (no rank) and a lineage scheme of the file's own. */
    private static PhylogenyNode genusTip( final String name, final String genus, final String strain, final String lineage ) {
        final PhylogenyNode n = leaf( name );
        cat( n, "vipr:Genus", genus );
        cat( n, "vipr:Strain", strain );
        cat( n, "repseq:Lineage_L1", lineage );
        return n;
    }

    /** A tip named for its species but carrying its ORDER as an in-tree rank annotation, so it self-resolves the
     *  colorization rank offline. */
    private static PhylogenyNode orderTip( final String species_name, final String order )
            throws PhyloXmlDataFormatException {
        final PhylogenyNode n = leaf( species_name );
        taxon( n, order, "order" );
        return n;
    }

    // ----- "Lineage as metadata fields": what "Annotate Clades by Rank" / "Colorize Subtrees via Taxonomic Rank"
    //       leave behind after an online run with "write each looked-up lineage into the tree" -- every tip carries
    //       its NCBI lineage as ncbi:order / ncbi:family / ncbi:genus / ncbi:species fields, NO internal node carries a
    //       taxonomy -- so the tree's OWN annotations place every tip offline: 4 clades at family, 3 at order.
    private static Phylogeny ncbiLineageMetadataTree() throws PhyloXmlDataFormatException {
        final PhylogenyNode felids = clade( 0.05, lineageTip( "Felis catus", "Carnivora", "Felidae", "Felis" ),
                                            lineageTip( "Panthera leo", "Carnivora", "Felidae", "Panthera" ) );
        final PhylogenyNode canids = clade( 0.05, lineageTip( "Canis lupus", "Carnivora", "Canidae", "Canis" ),
                                            lineageTip( "Vulpes vulpes", "Carnivora", "Canidae", "Vulpes" ) );
        final PhylogenyNode murids = clade( 0.04, lineageTip( "Mus musculus", "Rodentia", "Muridae", "Mus" ),
                                            lineageTip( "Rattus norvegicus", "Rodentia", "Muridae", "Rattus" ) );
        final PhylogenyNode hominids = clade( 0.03, lineageTip( "Homo sapiens", "Primates", "Hominidae", "Homo" ),
                                              lineageTip( "Pan troglodytes", "Primates", "Hominidae", "Pan" ) );
        final PhylogenyNode root = clade( 0, clade( 0.06, felids, canids ), clade( 0.05, murids, hominids ) );
        return tree( root, "Lineage as metadata fields (demo)",
                     "Synthetic mammal tree whose eight tips each carry their NCBI lineage as metadata fields "
                             + "(ncbi:order, ncbi:family, ncbi:genus, ncbi:species) -- exactly what Tools > Annotate "
                             + "Clades by Rank or Colorize Subtrees via Taxonomic Rank write into a tree after an "
                             + "online run with 'write each looked-up lineage into the tree' ticked -- and whose "
                             + "internal nodes carry NO taxonomy. With 'Taxa from: the tree's own annotations' every "
                             + "tip is placed OFFLINE by its fields: 4 clades at family (Felidae, Canidae, Muridae, "
                             + "Hominidae), 3 at order (Carnivora, Rodentia, Primates). Color by ncbi:family and "
                             + "search ncbi:order work on the same fields. Branch lengths are illustrative." );
    }

    // ----- "Check Internal Taxa against Tips & NCBI": six mammals whose tips carry their lineage as ncbi:<rank> fields
    //       (so the check runs OFFLINE), under FOUR internal annotations of which three are wrong in three different
    //       ways: "genus Felidae" over the cats (wrong RANK: the tips' lineages say family), "order Rodentia" over the
    //       cats and the dog (wrong TAXON: no tip below is a rodent; proposed Carnivora), "family Muridae" over the mice
    //       AND the human (NOT shared by all tips; proposed Mammalia), and "family Muridae" over the mice (consistent).
    private static Phylogeny internalTaxaCheckTree() throws PhyloXmlDataFormatException {
        final PhylogenyNode cats = clade( 0.05, classTip( "Felis catus", "Carnivora", "Felidae", "Felis" ),
                                          classTip( "Panthera leo", "Carnivora", "Felidae", "Panthera" ) );
        taxon( cats, "Felidae", "genus" ); // wrong rank
        final PhylogenyNode carnivores = clade( 0.04, cats, classTip( "Canis lupus", "Carnivora", "Canidae", "Canis" ) );
        taxon( carnivores, "Rodentia", "order" ); // wrong taxon
        final PhylogenyNode mice = clade( 0.03, classTip( "Mus musculus", "Rodentia", "Muridae", "Mus" ),
                                          classTip( "Rattus norvegicus", "Rodentia", "Muridae", "Rattus" ) );
        taxon( mice, "Muridae", "family" ); // consistent
        final PhylogenyNode mice_and_human = clade( 0.05, mice, classTip( "Homo sapiens", "Primates", "Hominidae", "Homo" ) );
        taxon( mice_and_human, "Muridae", "family" ); // not shared by the human
        final PhylogenyNode root = clade( 0, carnivores, mice_and_human );
        return tree( root, "Check internal taxa (demo)",
                     "Synthetic mammal tree whose six tips carry their NCBI lineage as metadata fields (ncbi:class "
                             + "... ncbi:species), so Analysis > Check Internal Taxa against Tips & NCBI runs OFFLINE, "
                             + "and whose four internal annotations are wrong in three different ways: 'genus Felidae' "
                             + "over the cats has the wrong RANK (the tips' lineages say family); 'order Rodentia' over "
                             + "the cats and the dog is the wrong TAXON (no tip below it is a rodent; Carnivora is "
                             + "proposed); 'family Muridae' over the mice and the human is NOT SHARED by all tips below "
                             + "it (Mammalia is proposed); 'family Muridae' over the two mice is consistent. The report "
                             + "lists the four findings with three corrections; Apply writes them (undoable)." );
    }

    /** A species tip with its lineage as ncbi: fields down from the class (Mammalia). */
    private static PhylogenyNode classTip( final String species, final String order, final String family,
                                           final String genus ) throws PhyloXmlDataFormatException {
        final PhylogenyNode n = lineageTip( species, order, family, genus );
        addProperty( n, "ncbi:class", "Mammalia", TEXT );
        return n;
    }

    /** A species tip carrying its lineage as ncbi:<rank> fields (plus the species as its taxonomy), as the lineage
     *  write-back leaves it. */
    private static PhylogenyNode lineageTip( final String species, final String order, final String family,
                                             final String genus ) throws PhyloXmlDataFormatException {
        final PhylogenyNode n = leaf( species );
        taxon( n, species, "species" );
        addProperty( n, "ncbi:order", order, TEXT );
        addProperty( n, "ncbi:family", family, TEXT );
        addProperty( n, "ncbi:genus", genus, TEXT );
        addProperty( n, "ncbi:species", species, TEXT );
        return n;
    }

    // ----- "Infer Ancestor Taxonomies": real, well-known species at the tips, NO taxonomy on the internal nodes.
    //       Run Analysis > Infer Ancestor Taxonomies and accept the online resolve -> each internal node is filled
    //       with the deepest taxon its descendants share (rank + NCBI tax-id). Needs an internet connection for the
    //       resolve (a tip's lineage is not stored in phyloXML, so this cannot be demonstrated offline).
    private static Phylogeny inferAncestorTaxonomiesTree() throws PhyloXmlDataFormatException {
        final PhylogenyNode primates = clade( 0.06, speciesTip( "Homo sapiens" ), speciesTip( "Pan troglodytes" ) );
        final PhylogenyNode rodents = clade( 0.05, speciesTip( "Mus musculus" ), speciesTip( "Rattus norvegicus" ) );
        final PhylogenyNode carnivores = clade( 0.05, speciesTip( "Felis catus" ), speciesTip( "Canis lupus" ) );
        final PhylogenyNode root = clade( 0, primates, clade( 0.04, rodents, carnivores ) );
        return tree( root, "Infer ancestral taxonomies (demo)",
                     "Synthetic vertebrate tree whose six tips are real, well-known species (Homo sapiens, Pan "
                             + "troglodytes, Mus musculus, Rattus norvegicus, Felis catus, Canis lupus) and whose "
                             + "internal nodes carry NO taxonomy. Run Analysis > Infer Ancestor Taxonomies and accept "
                             + "the online resolve: each internal node is filled with the deepest taxon its "
                             + "descendants share (e.g. Murinae, Carnivora, Boreoeutheria), with ranks and NCBI "
                             + "tax-ids where defined, so "
                             + "you can then Colorize / Annotate Clades by Rank on the inferred internal taxa. Requires "
                             + "an internet connection for the resolve." );
    }

    /** A tip carrying a real species scientific name (rank species), so the taxonomy service can resolve its lineage
     *  online for ancestral-taxonomy inference. */
    private static PhylogenyNode speciesTip( final String scientific_name ) throws PhyloXmlDataFormatException {
        final PhylogenyNode n = leaf( scientific_name );
        taxon( n, scientific_name, "species" );
        return n;
    }

    // ----- "Gene duplications & speciations (using NCBI taxonomy)": a small gene-family tree that DOES NOT come with a
    //       species tree. Every tip is a gene (its node NAME is the gene label) tagged with the real species it comes
    //       from (its <taxonomy> scientific name). The family was duplicated in the common ancestor of the three
    //       mammals into two paralogs (BCL2-like clade + BCLX-like clade), each then following the species tree
    //       (human+chimp)+mouse. Run Analysis > Infer Duplications & Speciations (using NCBI taxonomy): a species tree
    //       is built AUTOMATICALLY from the tips' NCBI taxonomy and GSDIR marks the ancestral gene duplication (red) and
    //       the speciations (green). Needs an internet connection for the resolve (a tip's lineage is not stored in
    //       phyloXML, so this cannot be demonstrated offline).
    private static Phylogeny reconciliationGeneTree() throws PhyloXmlDataFormatException {
        final PhylogenyNode bcl2 = clade( 0.04,
                clade( 0.06, geneTip( "BCL2_human", "Homo sapiens" ), geneTip( "BCL2_chimp", "Pan troglodytes" ) ),
                geneTip( "BCL2_mouse", "Mus musculus" ) );
        final PhylogenyNode bclx = clade( 0.04,
                clade( 0.06, geneTip( "BCLX_human", "Homo sapiens" ), geneTip( "BCLX_chimp", "Pan troglodytes" ) ),
                geneTip( "BCLX_mouse", "Mus musculus" ) );
        final PhylogenyNode root = clade( 0, bcl2, bclx );
        return tree( root, "Gene duplications & speciations (demo)",
                     "Synthetic gene-family tree with NO accompanying species tree. Each of the six tips is a gene "
                             + "(node name = gene label, e.g. BCL2_human) tagged with the real species it comes from "
                             + "(taxonomy scientific name: Homo sapiens, Pan troglodytes, Mus musculus). The family was "
                             + "duplicated in the mammalian common ancestor into two paralogs (BCL2-like + BCLX-like), "
                             + "each following the species tree (human+chimp)+mouse. Run Analysis > Infer Duplications & "
                             + "Speciations (using NCBI taxonomy): a species tree is built AUTOMATICALLY from the tips' "
                             + "NCBI taxonomy and GSDIR marks the ancestral gene DUPLICATION and the SPECIATIONS. "
                             + "Requires an internet connection for the resolve." );
    }

    // ----- "Bat phylogeny": a larger (34-tip) species tree of the bats (order Chiroptera), spanning both suborders and
    //       eight families. Every tip carries a full <taxonomy> -- common name, scientific (Latin) name, rank, and a
    //       taxonomic SYNONYM (mostly the original Vespertilio/Pteropus/Phyllostoma combination the species was first
    //       described in). Every INTERNAL node is annotated with its clade name + rank (order / suborder / superfamily /
    //       family / subfamily / genus), so Colorize / Annotate Clades by Rank works OFFLINE at any of those ranks and the
    //       Internal Taxonomy Key summarises the backbone. Topology follows the accepted two-suborder classification
    //       (Yinpterochiroptera + Yangochiroptera); it is schematic (illustrative branch lengths), not a rigorous estimate.
    private static Phylogeny batSpeciesTree() throws PhyloXmlDataFormatException {
        // --- Yinpterochiroptera ---
        final PhylogenyNode pteropodidae = namedClade( 0.05, "Pteropodidae", "family",
                batTip( "Large flying fox", "Pteropus vampyrus", "Vespertilio vampyrus" ),
                batTip( "Egyptian fruit bat", "Rousettus aegyptiacus", "Pteropus aegyptiacus" ),
                batTip( "Straw-coloured fruit bat", "Eidolon helvum", "Vespertilio vampyrus helvus" ) );
        final PhylogenyNode rhinolophidae = namedClade( 0.05, "Rhinolophidae", "family",
                batTip( "Greater horseshoe bat", "Rhinolophus ferrumequinum", "Vespertilio ferrumequinum" ),
                batTip( "Lesser horseshoe bat", "Rhinolophus hipposideros", "Vespertilio hipposideros" ) );
        final PhylogenyNode megadermatidae = namedClade( 0.06, "Megadermatidae", "family",
                batTip( "Greater false vampire bat", "Lyroderma lyra", "Megaderma lyra" ) );
        final PhylogenyNode rhinolophoidea = namedClade( 0.04, "Rhinolophoidea", "superfamily",
                rhinolophidae, megadermatidae );
        final PhylogenyNode yinptero = namedClade( 0.04, "Yinpterochiroptera", "suborder",
                pteropodidae, rhinolophoidea );

        // --- Yangochiroptera : Noctilionoidea ---
        final PhylogenyNode noctilionidae = namedClade( 0.06, "Noctilionidae", "family",
                batTip( "Greater bulldog bat", "Noctilio leporinus", "Vespertilio leporinus" ) );
        final PhylogenyNode phyllostomidae = namedClade( 0.05, "Phyllostomidae", "family",
                batTip( "Common vampire bat", "Desmodus rotundus", "Phyllostoma rotundum" ),
                batTip( "Seba's short-tailed bat", "Carollia perspicillata", "Vespertilio perspicillatus" ),
                batTip( "Pallas's long-tongued bat", "Glossophaga soricina", "Vespertilio soricinus" ) );
        final PhylogenyNode noctilionoidea = namedClade( 0.04, "Noctilionoidea", "superfamily",
                noctilionidae, phyllostomidae );

        // --- Yangochiroptera : Vespertilionoidea ---
        final PhylogenyNode molossidae = namedClade( 0.05, "Molossidae", "family",
                batTip( "Velvety free-tailed bat", "Molossus molossus", "Vespertilio molossus" ),
                batTip( "European free-tailed bat", "Tadarida teniotis", "Cephalotes teniotis" ) );
        final PhylogenyNode miniopteridae = namedClade( 0.06, "Miniopteridae", "family",
                batTip( "Common bent-wing bat", "Miniopterus schreibersii", "Vespertilio schreibersii" ) );
        // Vespertilionidae (vesper bats -- the largest family), split into subfamilies with genus clades
        final PhylogenyNode myotis = namedClade( 0.04, "Myotis", "genus",
                batTip( "Greater mouse-eared bat", "Myotis myotis", "Vespertilio myotis" ),
                batTip( "Little brown bat", "Myotis lucifugus", "Vespertilio lucifugus" ),
                batTip( "Daubenton's bat", "Myotis daubentonii", "Vespertilio daubentonii" ),
                batTip( "Natterer's bat", "Myotis nattereri", "Vespertilio nattereri" ) );
        final PhylogenyNode myotinae = namedClade( 0.04, "Myotinae", "subfamily", myotis );
        final PhylogenyNode pipistrellus = namedClade( 0.03, "Pipistrellus", "genus",
                batTip( "Common pipistrelle", "Pipistrellus pipistrellus", "Vespertilio pipistrellus" ),
                batTip( "Nathusius's pipistrelle", "Pipistrellus nathusii", "Vespertilio nathusii" ),
                batTip( "Kuhl's pipistrelle", "Pipistrellus kuhlii", "Vespertilio kuhlii" ) );
        final PhylogenyNode nyctalus = namedClade( 0.03, "Nyctalus", "genus",
                batTip( "Common noctule", "Nyctalus noctula", "Vespertilio noctula" ),
                batTip( "Leisler's bat", "Nyctalus leisleri", "Vespertilio leisleri" ) );
        final PhylogenyNode eptesicus = namedClade( 0.03, "Eptesicus", "genus",
                batTip( "Serotine bat", "Eptesicus serotinus", "Vespertilio serotinus" ),
                batTip( "Big brown bat", "Eptesicus fuscus", "Vespertilio fuscus" ) );
        final PhylogenyNode lasiurus = namedClade( 0.03, "Lasiurus", "genus",
                batTip( "Eastern red bat", "Lasiurus borealis", "Vespertilio borealis" ),
                batTip( "Hoary bat", "Lasiurus cinereus", "Vespertilio cinereus" ) );
        final PhylogenyNode vespertilioninae = namedClade( 0.04, "Vespertilioninae", "subfamily",
                pipistrellus, nyctalus, eptesicus, lasiurus,
                batTip( "Parti-coloured bat", "Vespertilio murinus", "Vespertilio discolor" ),
                batTip( "Savi's pipistrelle", "Hypsugo savii", "Vespertilio savii" ),
                batTip( "Tricolored bat", "Perimyotis subflavus", "Vespertilio subflavus" ),
                batTip( "Evening bat", "Nycticeius humeralis", "Vespertilio humeralis" ),
                batTip( "Pallid bat", "Antrozous pallidus", "Vespertilio pallidus" ) );
        final PhylogenyNode plecotinae = namedClade( 0.04, "Plecotinae", "subfamily",
                batTip( "Brown long-eared bat", "Plecotus auritus", "Vespertilio auritus" ),
                batTip( "Western barbastelle", "Barbastella barbastellus", "Vespertilio barbastellus" ),
                batTip( "Townsend's big-eared bat", "Corynorhinus townsendii", "Plecotus townsendii" ) );
        final PhylogenyNode vespertilionidae = namedClade( 0.04, "Vespertilionidae", "family",
                myotinae, vespertilioninae, plecotinae );
        final PhylogenyNode vespertilionoidea = namedClade( 0.03, "Vespertilionoidea", "superfamily",
                molossidae, miniopteridae, vespertilionidae );

        final PhylogenyNode yangochiro = namedClade( 0.04, "Yangochiroptera", "suborder",
                noctilionoidea, vespertilionoidea );
        final PhylogenyNode root = namedClade( 0, "Chiroptera", "order", yinptero, yangochiro );
        return tree( root, "Bat phylogeny (Chiroptera, demo)",
                     "A 34-species tree of the bats (order Chiroptera) across both suborders and eight families. Every "
                             + "TIP carries a full taxonomy -- common name, scientific name, and a taxonomic synonym (the "
                             + "original combination, e.g. Vespertilio pipistrellus) -- so turn on Display Data: Taxonomy "
                             + "to see the italic Latin names, or search the synonyms. Every INTERNAL node is annotated "
                             + "with its clade + rank (order / suborder / superfamily / family / subfamily / genus), so "
                             + "Tools > Colorize Subtrees via Taxonomic Rank -- and Annotate Clades by Rank -- work OFFLINE "
                             + "at 'family' (Pteropodidae, Rhinolophidae, Phyllostomidae, Vespertilionidae, ...) or 'genus', "
                             + "and Settings > Display > Internal Taxonomy Key lists the backbone. Schematic (illustrative "
                             + "branch lengths), not a rigorous phylogeny." );
    }

    /** A bat (or any) species tip: node name = common name; taxonomy carries the scientific (Latin) name, the common
     *  name, rank 'species', and a taxonomic synonym (the original combination). A null synonym is omitted. */
    private static PhylogenyNode batTip( final String common_name, final String scientific_name, final String synonym )
            throws PhyloXmlDataFormatException {
        final PhylogenyNode n = leaf( common_name );
        final Taxonomy t = new Taxonomy();
        t.setScientificName( scientific_name );
        t.setCommonName( common_name );
        t.setRank( "species" );
        if ( synonym != null ) {
            t.getSynonyms().add( synonym );
        }
        n.getNodeData().setTaxonomy( t );
        return n;
    }

    /** An internal clade node with a branch length AND a clade-name taxonomy at the given rank (order / family / ...),
     *  so the rank-based colorize / annotate tools and the Internal Taxonomy Key read it directly. */
    private static PhylogenyNode namedClade( final double branch_length, final String scientific_name, final String rank,
                                             final PhylogenyNode... kids ) throws PhyloXmlDataFormatException {
        final PhylogenyNode n = clade( branch_length, kids );
        taxon( n, scientific_name, rank );
        return n;
    }

    // ----- "Lagomorph time tree": a time-calibrated species tree of the rabbits, hares and pikas (order Lagomorpha),
    //       ages in Ma, all tips extant (0 Ma) so the axis reaches the present. Every tip carries a common + scientific
    //       name; every internal node is dated AND annotated with its clade + rank, so it auto-detects as a time tree and
    //       Colorize / Annotate Clades by Rank works offline. Turn on Settings > Overlays > Time axis: Geologic for the
    //       ICS geologic scale (the Lagomorpha crown is Eocene). Schematic divergence times, not a rigorous chronogram.
    private static Phylogeny lagomorphTimeTree() throws PhyloXmlDataFormatException {
        // --- Ochotonidae (pikas) : the Ochotona radiation (crown ~15 Ma, mid-Miocene). Only the genus Ochotona is
        //     extant, so the family crown IS the genus crown -- one node, labelled at family rank (the Leporidae vs
        //     Ochotonidae split is the headline for the family-rank colorize demo). ---
        final PhylogenyNode ochotonidae = datedTaxonNode( "Ochotonidae", "pikas", "family", 15,
                datedNamedTip( "American pika", "Ochotona princeps", 0 ),
                datedNamedTip( "Collared pika", "Ochotona collaris", 0 ),
                datedNamedTip( "Alpine pika", "Ochotona alpina", 0 ),
                datedNamedTip( "Plateau pika", "Ochotona curzoniae", 0 ),
                datedNamedTip( "Afghan pika", "Ochotona rufescens", 0 ) );

        // --- Leporidae (rabbits & hares), crown ~25 Ma (late Oligocene) ---
        final PhylogenyNode lepus = datedTaxonNode( "Lepus", "hares", "genus", 5, // hare crown radiation, Pliocene
                datedNamedTip( "European hare", "Lepus europaeus", 0 ),
                datedNamedTip( "Mountain hare", "Lepus timidus", 0 ),
                datedNamedTip( "Arctic hare", "Lepus arcticus", 0 ),
                datedNamedTip( "Snowshoe hare", "Lepus americanus", 0 ),
                datedNamedTip( "Black-tailed jackrabbit", "Lepus californicus", 0 ) );
        final PhylogenyNode sylvilagus = datedTaxonNode( "Sylvilagus", "cottontails", "genus", 7, // late Miocene
                datedNamedTip( "Eastern cottontail", "Sylvilagus floridanus", 0 ),
                datedNamedTip( "Desert cottontail", "Sylvilagus audubonii", 0 ) );
        // core Leporinae: hares + cottontails + the European rabbit + the pygmy rabbit
        final PhylogenyNode oryctolagus = datedNamedTip( "European rabbit", "Oryctolagus cuniculus", 0 );
        final PhylogenyNode brachylagus = datedNamedTip( "Pygmy rabbit", "Brachylagus idahoensis", 0 );
        final PhylogenyNode rabbits = datedTaxonNode( "", "", "", 10, oryctolagus, brachylagus );
        final PhylogenyNode hares_cottontails = datedTaxonNode( "", "", "", 12, lepus, sylvilagus );
        final PhylogenyNode crown_leporids = datedTaxonNode( "", "", "", 18, hares_cottontails, rabbits );
        // relict / basal leporid genera branching earlier
        final PhylogenyNode relicts = datedTaxonNode( "", "", "", 20,
                datedNamedTip( "Volcano rabbit", "Romerolagus diazi", 0 ),
                datedNamedTip( "Amami rabbit", "Pentalagus furnessi", 0 ),
                datedNamedTip( "Sumatran striped rabbit", "Nesolagus netscheri", 0 ),
                datedNamedTip( "Hispid hare", "Caprolagus hispidus", 0 ) );
        final PhylogenyNode leporidae = datedTaxonNode( "Leporidae", "rabbits & hares", "family", 25, crown_leporids,
                relicts );

        final PhylogenyNode root = datedTaxonNode( "Lagomorpha", "rabbits, hares & pikas", "order", 50, ochotonidae,
                leporidae );
        setTimeBranchLengths( root, 50 );
        final Phylogeny phy = tree( root, "Lagomorph time tree (demo)",
                                    "A time-calibrated species tree of the rabbits, hares and pikas (order Lagomorpha), "
                                            + "ages in Ma; all 18 tips are extant (0 Ma) so the axis reaches the present. "
                                            + "It auto-detects as a time tree; turn on Settings > Overlays > Time axis: "
                                            + "Geologic to draw the ICS geologic scale (the pika/rabbit split is Eocene, "
                                            + "the Lepus radiation Pliocene). Every tip carries a common + scientific name "
                                            + "and every internal node is dated and annotated with its clade + rank "
                                            + "(order Lagomorpha; families Leporidae, Ochotonidae; genera Lepus, "
                                            + "Sylvilagus, Ochotona), so Colorize / Annotate Clades by Rank works offline. "
                                            + "Schematic divergence times, not a rigorous chronogram." );
        phy.setDistanceUnit( "My" );
        return phy;
    }

    /** A dated tip with a common + scientific name: node name = common name, a phyloXML <date> (age in Ma), and a
     *  species-rank taxonomy. */
    private static PhylogenyNode datedNamedTip( final String common_name, final String scientific_name,
                                                final double age_ma ) throws PhyloXmlDataFormatException {
        final PhylogenyNode n = datedTip( common_name, age_ma );
        final Taxonomy t = new Taxonomy();
        t.setScientificName( scientific_name );
        t.setCommonName( common_name );
        t.setRank( "species" );
        n.getNodeData().setTaxonomy( t );
        return n;
    }

    /** A dated internal node carrying a clade-name TAXONOMY at the given rank, plus an optional common name (blank
     *  sci-name/rank = an unlabelled dated internal node). The clade name lives ONLY in the taxonomy (not the node name
     *  too), so the label isn't drawn twice; taxonomy display shows the clade (+ common name) + rank, and the
     *  rank-colorize / annotate tools read it. */
    private static PhylogenyNode datedTaxonNode( final String scientific_name, final String common_name,
                                                 final String rank, final double age_ma,
                                                 final PhylogenyNode... kids ) throws PhyloXmlDataFormatException {
        final PhylogenyNode n = new PhylogenyNode();
        n.getNodeData().setDate( new org.forester.phylogeny.data.Date( "", java.math.BigDecimal.valueOf( age_ma ),
                null, null, "mya" ) );
        for ( final PhylogenyNode k : kids ) {
            n.addAsChild( k );
        }
        if ( ( scientific_name != null ) && ( scientific_name.length() > 0 ) ) {
            taxon( n, scientific_name, rank );
            if ( ( common_name != null ) && ( common_name.length() > 0 ) ) {
                n.getNodeData().getTaxonomy().setCommonName( common_name );
                // display the common name via the node NAME (like the tips) -- it differs from the italic scientific
                // name, so the clade shows e.g. "Leporidae rabbits & hares" with no doubling
                n.setName( common_name );
            }
        }
        return n;
    }

    // ----- "Create Tanglegram": a linked PAIR of trees over the SAME eight taxa but with DIFFERENT topologies, so
    //       Analysis > Create Tanglegram draws crossing tip-to-tip connectors. Each tip's name IS its scientific
    //       name, so the pair links on either 'Node Name' or 'Taxonomy: Scientific Name'; each tip also carries a
    //       categorical 'clade' group, so the tanglegram's connectors can be coloured by clade. Open BOTH files.
    private static Phylogeny tanglegramTreeA() throws PhyloXmlDataFormatException {
        final PhylogenyNode root = clade( 0,
                                          clade( 0.05,
                                                 clade( 0.04, cladeTip( "Homo sapiens", "Primates" ),
                                                        cladeTip( "Pan troglodytes", "Primates" ) ),
                                                 clade( 0.04, cladeTip( "Mus musculus", "Rodentia" ),
                                                        cladeTip( "Rattus norvegicus", "Rodentia" ) ) ),
                                          clade( 0.05,
                                                 clade( 0.04, cladeTip( "Felis catus", "Carnivora" ),
                                                        cladeTip( "Canis lupus", "Carnivora" ) ),
                                                 clade( 0.04, cladeTip( "Gallus gallus", "Aves" ),
                                                        cladeTip( "Danio rerio", "Actinopterygii" ) ) ) );
        return tree( root, "Tanglegram tree A",
                     "One of a linked PAIR of demo trees for Analysis > Create Tanglegram. Its eight tips are the "
                             + "same eight species as 'tanglegram-tree-b.xml' but arranged in a different topology, "
                             + "so the tanglegram's tip-to-tip connectors cross. Open BOTH tanglegram-tree files, "
                             + "then run Analysis > Create Tanglegram and link on Node Name or Taxonomy: Scientific "
                             + "Name. Each tip also carries a categorical 'clade' group, so in the tanglegram window "
                             + "you can set Colour: clade to colour the connectors by clade." );
    }

    private static Phylogeny tanglegramTreeB() throws PhyloXmlDataFormatException {
        final PhylogenyNode root = clade( 0,
                                          clade( 0.05,
                                                 clade( 0.04, cladeTip( "Homo sapiens", "Primates" ),
                                                        cladeTip( "Mus musculus", "Rodentia" ) ),
                                                 clade( 0.04, cladeTip( "Pan troglodytes", "Primates" ),
                                                        cladeTip( "Felis catus", "Carnivora" ) ) ),
                                          clade( 0.05,
                                                 clade( 0.04, cladeTip( "Rattus norvegicus", "Rodentia" ),
                                                        cladeTip( "Canis lupus", "Carnivora" ) ),
                                                 clade( 0.04, cladeTip( "Danio rerio", "Actinopterygii" ),
                                                        cladeTip( "Gallus gallus", "Aves" ) ) ) );
        return tree( root, "Tanglegram tree B",
                     "The companion of 'tanglegram-tree-a.xml' for Analysis > Create Tanglegram: the same eight "
                             + "species in a different topology, so the linked connectors cross. Open both files "
                             + "and link on Node Name or Taxonomy: Scientific Name; set Colour: clade in the "
                             + "tanglegram window to colour the connectors by clade." );
    }

    /** A tanglegram tip: a species (name + taxonomy) plus a categorical 'clade' group, so a tanglegram's connectors
     *  can be coloured by clade. Its terminal branch length VARIES per species (deterministically, from the name) so
     *  the pair is non-ultrametric -- the tanglegram window's "Branch lengths" (aligned-phylogram) toggle then draws
     *  the branches to scale with dotted tip leaders, instead of a flat cladogram. */
    private static PhylogenyNode cladeTip( final String scientific_name, final String clade )
            throws PhyloXmlDataFormatException {
        final PhylogenyNode n = speciesTip( scientific_name );
        n.setDistanceToParent( 0.01 + ( ( Math.abs( scientific_name.hashCode() ) % 7 ) * 0.01 ) ); // 0.01..0.07
        cat( n, "data:clade", clade );
        return n;
    }

    // ----- "Create Tanglegram" with a link field PER tree: a GENE tree whose tips are gene accessions (the species
    //       is in each tip's Taxonomy) paired with a SPECIES tree whose tips ARE the species names. The same species
    //       live in DIFFERENT fields, so the two trees are linked on DIFFERENT fields: link the gene tree on
    //       'Taxonomy: Scientific Name' and the species tree on 'Node Name'. A single shared field links nothing.
    private static Phylogeny tanglegramGeneTree() throws PhyloXmlDataFormatException {
        final PhylogenyNode root = clade( 0,
                                          clade( 0.05,
                                                 clade( 0.04, geneTip( "ENSG001", "Homo sapiens" ),
                                                        geneTip( "ENSG002", "Pan troglodytes" ) ),
                                                 clade( 0.04, geneTip( "ENSG003", "Mus musculus" ),
                                                        geneTip( "ENSG004", "Rattus norvegicus" ) ) ),
                                          clade( 0.05,
                                                 clade( 0.04, geneTip( "ENSG005", "Felis catus" ),
                                                        geneTip( "ENSG006", "Canis lupus" ) ),
                                                 clade( 0.04, geneTip( "ENSG007", "Gallus gallus" ),
                                                        geneTip( "ENSG008", "Danio rerio" ) ) ) );
        return tree( root, "Tanglegram gene tree",
                     "A GENE tree for Analysis > Create Tanglegram, paired with 'tanglegram-species-tree.xml'. Its "
                             + "tip NAMES are gene accessions; each tip's species is in its Taxonomy (Scientific "
                             + "Name). The companion stores the same eight species as plain tip NAMES. Open BOTH "
                             + "files, run Analysis > Create Tanglegram, and link the trees on DIFFERENT fields "
                             + "holding the same value: 'Link first tree by: Taxonomy: Scientific Name' and 'Link "
                             + "second tree by: Node Name'. (A single shared field links nothing here.)" );
    }

    private static Phylogeny tanglegramSpeciesTree() {
        final PhylogenyNode root = clade( 0,
                                          clade( 0.05,
                                                 clade( 0.04, leaf( "Homo sapiens" ), leaf( "Mus musculus" ) ),
                                                 clade( 0.04, leaf( "Pan troglodytes" ), leaf( "Felis catus" ) ) ),
                                          clade( 0.05,
                                                 clade( 0.04, leaf( "Rattus norvegicus" ), leaf( "Canis lupus" ) ),
                                                 clade( 0.04, leaf( "Danio rerio" ), leaf( "Gallus gallus" ) ) ) );
        return tree( root, "Tanglegram species tree",
                     "A SPECIES tree for Analysis > Create Tanglegram, paired with 'tanglegram-gene-tree.xml'. Its "
                             + "tip NAMES are the species names. Link it on 'Node Name' while linking the gene tree "
                             + "on 'Taxonomy: Scientific Name' -- the same species stored in different fields." );
    }

    /** A gene-tree tip for the cross-field tanglegram demo: an accession NODE NAME plus the species in the taxonomy
     *  (Scientific Name), so the tip's node name and its species differ. */
    private static PhylogenyNode geneTip( final String accession, final String scientific_name )
            throws PhyloXmlDataFormatException {
        final PhylogenyNode n = leaf( accession );
        taxon( n, scientific_name, "species" );
        return n;
    }

    // ----- "Create Tanglegram" with an ASSOCIATION FILE: a cophylogenetic HOST tree (pocket gophers) and PARASITE
    //       tree (their chewing lice) whose tip names share NOTHING, linked through 'tanglegram-association.tsv'
    //       (host<TAB>louse). No field value join can pair them -- this is the parasite-vs-host case. Open BOTH trees,
    //       run Analysis > Create Tanglegram, link BOTH on Node Name, tick "Link by an association file" and choose
    //       tanglegram-association.tsv. The two topologies differ (a host switch), so a few connectors cross.
    private static Phylogeny tanglegramHostTree() {
        final PhylogenyNode root = clade( 0,
                                          clade( 0.05, leaf( "Thomomys_bottae" ), leaf( "Thomomys_talpoides" ) ),
                                          clade( 0.05,
                                                 clade( 0.04, leaf( "Geomys_bursarius" ),
                                                        leaf( "Cratogeomys_merriami" ) ),
                                                 clade( 0.04, leaf( "Orthogeomys_hispidus" ),
                                                        leaf( "Zygogeomys_trichopus" ) ) ) );
        return tree( root, "Tanglegram host tree (pocket gophers)",
                     "A HOST tree (pocket gophers) for Analysis > Create Tanglegram, paired with "
                             + "'tanglegram-parasite-tree.xml' (their chewing lice). The host and parasite tip names "
                             + "share nothing, so they are linked through the two-column 'tanglegram-association.tsv' "
                             + "(host<TAB>louse). Open BOTH trees, run Analysis > Create Tanglegram, link BOTH on "
                             + "Node Name, tick \"Link by an association file\" and choose tanglegram-association.tsv. "
                             + "The two topologies differ (a host switch), so some connectors cross." );
    }

    private static Phylogeny tanglegramParasiteTree() {
        final PhylogenyNode root = clade( 0,
                                          clade( 0.05, leaf( "Geomydoecus_actuosi" ), leaf( "Geomydoecus_thomomyus" ) ),
                                          clade( 0.05,
                                                 clade( 0.04, leaf( "Geomydoecus_panamensis" ),
                                                        leaf( "Geomydoecus_trichopi" ) ),
                                                 clade( 0.04, leaf( "Geomydoecus_ewingi" ),
                                                        leaf( "Geomydoecus_perotensis" ) ) ) );
        return tree( root, "Tanglegram parasite tree (chewing lice)",
                     "A PARASITE tree (chewing lice) for Analysis > Create Tanglegram, the companion of "
                             + "'tanglegram-host-tree.xml'. Its tips are louse names, unrelated to the host names, so "
                             + "the trees are linked through 'tanglegram-association.tsv' (host<TAB>louse), not by "
                             + "value. See the host-tree description for the steps." );
    }

    /** The two-column (host<TAB>louse) association table linking 'tanglegram-host-tree.xml' to
     *  'tanglegram-parasite-tree.xml'. No header row: one association per line, tab-separated. */
    private static String tanglegramAssociationTsv() {
        return "Thomomys_bottae\tGeomydoecus_actuosi\n" + "Thomomys_talpoides\tGeomydoecus_thomomyus\n"
                + "Geomys_bursarius\tGeomydoecus_ewingi\n" + "Cratogeomys_merriami\tGeomydoecus_perotensis\n"
                + "Orthogeomys_hispidus\tGeomydoecus_panamensis\n" + "Zygogeomys_trichopus\tGeomydoecus_trichopi\n";
    }

    // ----- "Zebra Stripes": a wider (16-tip) tree with a categorical 'host' + numeric 'reads' per tip, so the faint
    //       alternating row bands help track a label across to its annotation columns. Load -> Settings > Display >
    //       Zebra Stripes (optionally Tools > Annotation Fields).
    private static Phylogeny zebraStripesTree() {
        final String[] hosts = { "Human", "Avian", "Swine", "Bat" };
        final PhylogenyNode[] clades = new PhylogenyNode[ 4 ];
        int n = 1;
        for( int c = 0; c < 4; c++ ) {
            final PhylogenyNode[] leaves = new PhylogenyNode[ 4 ];
            for( int i = 0; i < 4; i++, n++ ) {
                final PhylogenyNode leaf = leaf( String.format( Locale.ROOT, "isolate_%02d", n ) );
                cat( leaf, "data:host", hosts[ c ] );
                num( leaf, "data:reads", Integer.toString( 100 * n ) );
                leaves[ i ] = leaf;
            }
            clades[ c ] = clade( 0.05, leaves );
        }
        final PhylogenyNode root = clade( 0, clade( 0.04, clades[ 0 ], clades[ 1 ] ),
                                          clade( 0.04, clades[ 2 ], clades[ 3 ] ) );
        return tree( root, "Zebra stripes (demo)",
                "Synthetic 16-tip tree with a categorical 'host' and numeric 'reads' per tip. Turn on Settings > "
                        + "Display > Zebra Stripes -- faint alternating row bands make it easy to track a tip label "
                        + "across to its metadata columns (Tools > Metadata Fields)." );
    }

    // ----- "Reverse Tip Order": an 8-tip ladder (caterpillar) tree with sequentially-numbered tips, so the tip order
    //       (and the staircase) visibly inverts when reversed. Load -> Settings > Display > Reverse Tip Order.
    private static Phylogeny reverseTipOrderTree() {
        // build the caterpillar bottom-up: tip_08/tip_07 at the deepest fork, then prepend tip_06..tip_01
        PhylogenyNode n = clade( 0.07, blLeaf( "tip_07", 0.06 ), blLeaf( "tip_08", 0.06 ) );
        for( int i = 6; i >= 1; i-- ) {
            n = clade( 0.07, blLeaf( String.format( Locale.ROOT, "tip_%02d", i ), 0.06 ), n );
        }
        return tree( n, "Reverse tip order (demo)",
                "Synthetic 8-tip ladder tree with sequentially-numbered tips (tip_01 first). Turn on Settings > "
                        + "Display > Reverse Tip Order to reverse the tip order -- the staircase inverts and tip_08 "
                        + "moves to the other end. Display-only; the tree data is unchanged." );
    }

    // ----- "Search emphasis" (Bold Found Labels / Dim Non-Matches): 15 tips of which four are "*_kinase", scattered
    //       across the tree, so searching "kinase" highlights a subset. Search box a for "kinase", then turn on
    //       Settings > Display > Bold Found Labels and/or Dim Non-Matches.
    private static Phylogeny searchEmphasisTree() {
        final PhylogenyNode a = conf( clade( 0.05, leaf( "AKT1_kinase" ), leaf( "actin" ), leaf( "tubulin" ),
                                             leaf( "MAPK1_kinase" ), leaf( "myosin" ) ), 88 );
        final PhylogenyNode b = conf( clade( 0.05, leaf( "src_kinase" ), leaf( "collagen" ), leaf( "keratin" ),
                                             leaf( "histone_H3" ), leaf( "ubiquitin" ) ), 92 );
        final PhylogenyNode c = conf( clade( 0.05, leaf( "CDK2_kinase" ), leaf( "GAPDH" ), leaf( "beta_globin" ),
                                             leaf( "insulin" ), leaf( "albumin" ) ), 76 );
        final PhylogenyNode root = clade( 0, conf( clade( 0.04, a, b ), 95 ), c );
        return tree( root, "Search emphasis (demo)",
                "Synthetic 15-tip tree; four tips are '*_kinase', scattered across the tree, with branch lengths and "
                        + "bootstrap support on the internal nodes. Search (box a) for \"kinase\", then turn on "
                        + "Settings > Display > Bold Found Labels and/or Dim Non-Matches -- the four hits go bold "
                        + "while the rest (names AND their support / branch-length numbers) fade toward the background." );
    }

    /** Adds a bootstrap confidence to a node's incoming branch (so the demo can show support values). */
    private static PhylogenyNode conf( final PhylogenyNode node, final double value ) {
        node.getBranchData().addConfidence( new Confidence( value, "bootstrap" ) );
        return node;
    }

    // ----- "Root at top / bottom" orientation: a small balanced phylogram with branch lengths and bootstrap support,
    //       so the vertical orientation shows a dendrogram with 45-degree tip labels and UPRIGHT support / branch-length
    //       numbers. Load -> Settings > Display > Orientation: root at top. (Later: pairs with columns below the tips.)
    private static Phylogeny rootOnTopTree() {
        final PhylogenyNode mammals = conf( clade( 0.10,
                conf( clade( 0.08, blLeaf( "Human", 0.06 ), blLeaf( "Chimp", 0.05 ), blLeaf( "Gorilla", 0.07 ) ), 96 ),
                conf( clade( 0.09, blLeaf( "Mouse", 0.11 ), blLeaf( "Rat", 0.10 ) ), 88 ) ), 99 );
        final PhylogenyNode birds = conf( clade( 0.12,
                conf( clade( 0.07, blLeaf( "Chicken", 0.09 ), blLeaf( "Turkey", 0.08 ) ), 90 ),
                conf( clade( 0.10, blLeaf( "Finch", 0.12 ), blLeaf( "Sparrow", 0.11 ) ), 84 ) ), 97 );
        final PhylogenyNode fish = conf( clade( 0.14, blLeaf( "Zebrafish", 0.16 ), blLeaf( "Salmon", 0.15 ),
                                                blLeaf( "Trout", 0.14 ) ), 91 );
        final PhylogenyNode root = clade( 0, conf( clade( 0.06, mammals, birds ), 100 ), fish );
        final Phylogeny phy = tree( root, "Root at top (demo)",
                "Synthetic 12-tip vertebrate phylogram with branch lengths (substitutions/site) and bootstrap support "
                        + "on the internal nodes. Set Settings > Display > Orientation to \"Root at Top\" (or \"Root at "
                        + "Bottom\"): the tree becomes a vertical dendrogram with vertical tip labels, while the support "
                        + "and branch-length numbers stay upright." );
        phy.setDistanceUnit( "substitutions/site" );
        return phy;
    }

    // ----- "Scale Axis": a phylogram whose branch lengths (substitutions/site) span a useful range, so the labeled
    //       distance axis shows nice ticks. Load -> Settings > Display > Scale Axis.
    private static Phylogeny scaleAxisTree() {
        final PhylogenyNode root = clade( 0,
                clade( 0.12, blLeaf( "Homo_sapiens", 0.20 ), blLeaf( "Pan_troglodytes", 0.35 ),
                       clade( 0.18, blLeaf( "Mus_musculus", 0.30 ), blLeaf( "Rattus_norvegicus", 0.15 ) ) ),
                clade( 0.10, blLeaf( "Gallus_gallus", 0.45 ), blLeaf( "Xenopus_laevis", 0.25 ),
                       clade( 0.22, blLeaf( "Danio_rerio", 0.40 ), blLeaf( "Drosophila_melanogaster", 0.20 ) ) ) );
        final Phylogeny phy = tree( root, "Scale axis (demo)",
                "Synthetic gene-family phylogram with branch lengths in substitutions/site (max depth ~0.7). Turn on "
                        + "Settings > Display > Scale Axis to read a labeled distance axis with ticks along the bottom." );
        phy.setDistanceUnit( "substitutions/site" );
        return phy;
    }

    // ----- "Break Long Branches": an ingroup with normal (~0.1-0.3) branches plus one distant, fast-evolving outgroup
    //       on a ~4.0 branch that squashes the rest. Turn on Settings > Layout > Break Long Branches.
    private static Phylogeny longBranchBreakTree() {
        final PhylogenyNode primates = conf( clade( 0.20, blLeaf( "Homo_sapiens", 0.18 ),
                                                    blLeaf( "Pan_troglodytes", 0.15 ) ), 98 );
        final PhylogenyNode rodents = conf( clade( 0.22, blLeaf( "Mus_musculus", 0.25 ),
                                                   blLeaf( "Rattus_norvegicus", 0.20 ) ), 95 );
        final PhylogenyNode mammals = conf( clade( 0.15, primates, rodents ), 99 );
        final PhylogenyNode others = conf( clade( 0.18, blLeaf( "Gallus_gallus", 0.30 ),
                                                  blLeaf( "Xenopus_laevis", 0.28 ) ), 88 );
        final PhylogenyNode root = clade( 0, mammals, others, blLeaf( "Fast_evolving_outgroup", 4.0 ) );
        final Phylogeny phy = tree( root, "Break long branches (demo)",
                "Synthetic phylogram whose ingroup branches are ~0.1-0.3 substitutions/site (with bootstrap support on "
                        + "the internal nodes) while one distant, fast-evolving outgroup sits on a ~4.0 branch that "
                        + "squashes the rest. Turn on Settings > Layout > Break Long Branches: the outgroup is drawn "
                        + "shortened with a break mark (its true length is still shown as the label) and the ingroup "
                        + "reclaims the freed width; the support values stay clear of the break mark." );
        phy.setDistanceUnit( "substitutions/site" );
        return phy;
    }

    // ----- "Extract Dates from Labels": tips carry the sampling DATE in the label (mixed formats), no structured <date>
    private static Phylogeny dateInLabelsTree() {
        final PhylogenyNode root = clade( 0,
                clade( 0.2, blLeaf( "hCoV-19/China/WH-01/2019-12-30", 0.1 ),
                       blLeaf( "hCoV-19/Japan/TY/2020-01", 0.2 ),
                       blLeaf( "hCoV-19/Italy/LOM-2020-02-20", 0.3 ) ),
                clade( 0.5, blLeaf( "hCoV-19/USA/CA-2020-03-15", 0.4 ), blLeaf( "hCoV-19/UK/ENG-2020-09-20", 0.9 ),
                       clade( 1.0, blLeaf( "hCoV-19/India/delta/2021-04-10", 0.5 ),
                              blLeaf( "hCoV-19/SouthAfrica/omicron/2021-11-25", 1.2 ),
                              blLeaf( "hCoV-19/USA/BA2/2022-02-14", 1.4 ) ) ),
                clade( 0.1, blLeaf( "A/swine/2019", 0.1 ), blLeaf( "GISAID/01-Dec-2021", 2.0 ) ) );
        return tree( root, "Dates in tip labels (demo)",
                "Synthetic SARS-CoV-2-like tree whose tips carry the SAMPLING DATE in the label (mixed formats: ISO "
                        + "2020-02-20, ISO year-month 2020-01, bare year 2019, month-name 01-Dec-2021) but NO "
                        + "structured <date>. Run Tools > Extract Dates from Labels... to pull each date into a <date> "
                        + "+ a Color-by-able data:date metadata field. The tree stays on its distance scale: tip dates "
                        + "alone do not make its branch lengths years (Settings > Overlays > Time Axis > Calendar if they are)." );
    }

    // ----- "Node Age Bars (HPD)": a dated (ultrametric) mammal phylogram, branch lengths = time (My). Each internal
    //       node carries a phyloXML <date> (value = node age, min/max = its 95% interval), the native age model.
    //       Load -> view as phylogram -> Settings > Display > Node Age Bars (HPD). Root age 90 My; every root-to-tip = 90.
    private static Phylogeny hpdBarsTree() {
        final PhylogenyNode homo_pan = hpdClade( 2, 7, 6, 9, blLeaf( "Homo_sapiens", 7 ), blLeaf( "Pan_troglodytes", 7 ) );
        final PhylogenyNode homininae = hpdClade( 11, 9, 7, 12, blLeaf( "Gorilla_gorilla", 9 ), homo_pan );
        final PhylogenyNode hominidae = hpdClade( 54, 20, 16, 25, blLeaf( "Pongo_abelii", 20 ), homininae );
        final PhylogenyNode primates = hpdClade( 16, 74, 66, 80, blLeaf( "Macaca_mulatta", 74 ), hominidae );
        final PhylogenyNode root = hpdClade( 0, 90, 82, 98, blLeaf( "Mus_musculus", 90 ), primates );
        final Phylogeny phy = tree( root, "Node age HPD bars (demo)",
                "Synthetic dated (ultrametric) mammal phylogram; branch lengths are time in millions of years. Each "
                        + "internal node carries a phyloXML <date> (age + 95% interval). View as a phylogram and turn "
                        + "on Settings > Display > Node Age Bars (HPD)." );
        phy.setDistanceUnit( "My" );
        return phy;
    }

    // ----- "Geologic time axis": a schematic time-calibrated archosaur tree (ages in Ma), including Archaeopteryx in
    //       the Late Jurassic. Extant tips (Crocodylia, modern birds) sit at 0 Ma so the axis reaches the present;
    //       branch lengths are age differences (a proper time tree). Turn on Settings > Overlays > Time axis: Geologic.
    private static Phylogeny dinosaurTimeTree() {
        final PhylogenyNode croc = datedTip( "Crocodylia", 0 );
        final PhylogenyNode birds = datedTip( "Aves (modern birds)", 0 );
        final PhylogenyNode archaeopteryx = datedTip( "Archaeopteryx", 150 );
        final PhylogenyNode trex = datedTip( "Tyrannosaurus", 66 );
        final PhylogenyNode diplodocus = datedTip( "Diplodocus", 150 );
        final PhylogenyNode stegosaurus = datedTip( "Stegosaurus", 150 );
        final PhylogenyNode triceratops = datedTip( "Triceratops", 66 );
        final PhylogenyNode paraves = datedNode( "Paraves", 165, archaeopteryx, birds );
        final PhylogenyNode theropoda = datedNode( "Theropoda", 231, trex, paraves );
        final PhylogenyNode saurischia = datedNode( "Saurischia", 232, diplodocus, theropoda );
        final PhylogenyNode ornithischia = datedNode( "Ornithischia", 235, stegosaurus, triceratops );
        final PhylogenyNode dinosauria = datedNode( "Dinosauria", 240, ornithischia, saurischia );
        final PhylogenyNode root = datedNode( "Archosauria", 250, croc, dinosauria );
        setTimeBranchLengths( root, 250 ); // branch length = parent age - node age -> a proper time phylogram
        final Phylogeny phy = tree( root, "Dinosaur time tree (demo)",
                                    "A schematic, time-calibrated archosaur tree (ages in Ma), with Archaeopteryx in "
                                            + "the Late Jurassic. It is auto-detected as a time tree; turn on "
                                            + "Settings > Overlays > Time axis: Geologic to draw the coloured ICS "
                                            + "geologic axis (Period over Epoch). Extant tips (Crocodylia, modern "
                                            + "birds) are at 0 Ma so the axis reaches the present; the extinct taxa "
                                            + "sit at their ages (Late Jurassic / Late Cretaceous). Schematic, not a "
                                            + "rigorous phylogeny." );
        phy.setDistanceUnit( "My" );
        return phy;
    }

    // ----- "Stage-level geologic axis": a fossil-only Late Cretaceous dinosaur tree. Nothing in it reaches the
    //       present, so the window it spans (66 - 100 Ma) sits inside ONE Series, the Late Cretaceous -- which is
    //       what makes the axis drop a rank and band Epoch over STAGE (Maastrichtian, Campanian, Santonian,
    //       Coniacian, Turonian, Cenomanian) instead of showing two enormous Cretaceous blocks.
    private static Phylogeny lateCretaceousTree() {
        final PhylogenyNode ankylosaurus = datedTip( "Ankylosaurus", 66 );        // Maastrichtian
        final PhylogenyNode triceratops = datedTip( "Triceratops", 66 );          // Maastrichtian
        final PhylogenyNode parasaurolophus = datedTip( "Parasaurolophus", 73 );  // Campanian
        final PhylogenyNode tyrannosaurus = datedTip( "Tyrannosaurus", 66 );      // Maastrichtian
        final PhylogenyNode velociraptor = datedTip( "Velociraptor", 71 );        // Campanian
        final PhylogenyNode carcharodontosaurus = datedTip( "Carcharodontosaurus", 94 ); // Cenomanian
        final PhylogenyNode spinosaurus = datedTip( "Spinosaurus", 94 );          // Cenomanian
        final PhylogenyNode coelurosauria = datedNode( "Coelurosauria", 90, tyrannosaurus, velociraptor );
        final PhylogenyNode avetheropoda = datedNode( "Avetheropoda", 96, carcharodontosaurus, coelurosauria );
        final PhylogenyNode theropoda = datedNode( "Theropoda", 98, spinosaurus, avetheropoda );
        final PhylogenyNode ornithopoda = datedNode( "Ornithopoda + Ceratopsia", 92, parasaurolophus, triceratops );
        final PhylogenyNode ornithischia = datedNode( "Ornithischia", 96, ankylosaurus, ornithopoda );
        final PhylogenyNode root = datedNode( "Dinosauria", 100, ornithischia, theropoda );
        setTimeBranchLengths( root, 100 );
        final Phylogeny phy = tree( root, "Late Cretaceous dinosaurs (demo)",
                                    "A schematic, time-calibrated tree of Late Cretaceous dinosaurs (ages in Ma). "
                                            + "Every taxon is extinct, so the tree spans only 66 - 100 Ma -- one "
                                            + "Series -- and the geologic axis (Settings > Overlays > Time axis: "
                                            + "Geologic) drops a rank and bands the Late Cretaceous over its STAGES: "
                                            + "Maastrichtian, Campanian, Santonian, Coniacian, Turonian, Cenomanian. "
                                            + "A deeper tree such as dinosaur-time-tree.xml gets Period over Epoch "
                                            + "instead. Schematic, not a rigorous phylogeny." );
        phy.setDistanceUnit( "My" );
        return phy;
    }

    /** A schematic horse (equid) phylogeny where each tip is a genus carrying a stratigraphic RANGE (First/Last
     *  Appearance Datum) as a phyloXML date value+min+max, so the "Fossil Range Bars (FAD/LAD)" overlay draws each
     *  taxon's known duration as a capped bar. Each genus is placed at its LAD (last appearance), so the range bar runs
     *  back over the terminal branch toward the older FAD and the tip label sits clear to the right; the extant Equus
     *  reaches 0 Ma, so the tree is a proper time phylogram and the geologic axis reaches the present. */
    private static Phylogeny fossilRangeTree() {
        // fossilTip( name, placement age = LAD, FAD (oldest), LAD (youngest) ) -- all in Ma
        final PhylogenyNode eohippus = fossilTip( "Eohippus", 48, 55, 48 );
        final PhylogenyNode mesohippus = fossilTip( "Mesohippus", 30, 38, 30 );
        final PhylogenyNode merychippus = fossilTip( "Merychippus", 11, 17, 11 );
        final PhylogenyNode pliohippus = fossilTip( "Pliohippus", 6, 12, 6 );
        final PhylogenyNode equus = fossilTip( "Equus", 0, 4.5, 0 ); // extant -> placed at the present, range back to 4.5 Ma
        final PhylogenyNode n4 = datedNode( "", 13, pliohippus, equus );
        final PhylogenyNode n3 = datedNode( "", 20, merychippus, n4 );
        final PhylogenyNode n2 = datedNode( "", 42, mesohippus, n3 );
        final PhylogenyNode root = datedNode( "Equidae", 58, eohippus, n2 );
        setTimeBranchLengths( root, 58 );
        final Phylogeny phy = tree( root, "Fossil ranges (equid evolution, demo)",
                                    "A schematic horse (Equidae) evolutionary tree (ages in Ma) where each genus carries "
                                            + "a stratigraphic range -- its First Appearance Datum (oldest) and Last "
                                            + "Appearance Datum (youngest) -- as a phyloXML date min/max. It is "
                                            + "auto-detected as a time tree and \"Fossil Range Bars (FAD/LAD)\" turns on, "
                                            + "drawing each taxon's known duration as a capped bar. Turn on Settings > "
                                            + "Overlays > Time axis: Geologic to read the ranges against the coloured ICS "
                                            + "geologic axis; the extant Equus reaches 0 Ma so the axis reaches the "
                                            + "present. Schematic, not a rigorous phylogeny or literal ranges." );
        phy.setDistanceUnit( "My" );
        return phy;
    }

    /** A schematic, FOSSIL-ONLY ammonite tree: every tip is an extinct Mesozoic genus and the youngest tips die at the
     *  end-Cretaceous (K-Pg, 66 Ma), so NO tip reaches the present (age 0). This exercises the fossil-only geologic-axis
     *  alignment (maxDistanceToRoot < rootAge): the bands must line up with the branches over [66, 250] Ma rather than
     *  wrongly pinning age 0 to the youngest tip. Each genus also carries a FAD/LAD range for the fossil range bars. */
    private static Phylogeny ammoniteTimeTree() {
        // fossilTip( name, placement age = LAD, FAD (oldest), LAD (youngest) ) -- all in Ma
        final PhylogenyNode ceratites = fossilTip( "Ceratites", 235, 245, 235 );       // Middle Triassic
        final PhylogenyNode psiloceras = fossilTip( "Psiloceras", 199, 201, 199 );     // earliest Jurassic
        final PhylogenyNode perisphinctes = fossilTip( "Perisphinctes", 152, 163, 152 ); // Late Jurassic
        final PhylogenyNode baculites = fossilTip( "Baculites", 66, 83, 66 );          // Late Cretaceous -> K-Pg
        final PhylogenyNode scaphites = fossilTip( "Scaphites", 66, 90, 66 );          // Late Cretaceous -> K-Pg
        final PhylogenyNode n4 = datedNode( "", 95, baculites, scaphites );
        final PhylogenyNode n3 = datedNode( "", 170, perisphinctes, n4 );
        final PhylogenyNode n2 = datedNode( "", 210, psiloceras, n3 );
        final PhylogenyNode root = datedNode( "Ammonoidea", 250, ceratites, n2 );
        setTimeBranchLengths( root, 250 );
        final Phylogeny phy = tree( root, "Ammonite time tree (fossil-only, demo)",
                                    "A schematic ammonite (Ammonoidea) tree (ages in Ma) in which EVERY genus is extinct "
                                            + "-- the youngest tips (Baculites, Scaphites) die at the end-Cretaceous "
                                            + "(K-Pg, 66 Ma), so NO tip reaches the present. Show it as a phylogram (P) "
                                            + "and turn on Settings > Overlays > Time axis: Geologic to read the tree "
                                            + "against the ICS intervals (Triassic / Jurassic / Cretaceous): the coloured "
                                            + "bands line up with the branches over 250-66 Ma, and the youngest tips sit "
                                            + "at the K-Pg boundary rather than at the present -- the fossil-only case. "
                                            + "Each genus also carries a FAD/LAD range (Fossil Range Bars). Schematic, "
                                            + "not a rigorous phylogeny or literal ranges." );
        phy.setDistanceUnit( "My" );
        return phy;
    }

    /** A schematic, time-calibrated tree of the three domains of life reaching back to ~3.8 Ga (LUCA, deep in the
     *  Archean) -- so the geologic axis picks the DEEP-TIME (Eon over Era) band pair and the Precambrian is not blank. */
    private static Phylogeny deepTimeTree() {
        final PhylogenyNode cyano = datedTip( "Cyanobacteria", 0 );
        final PhylogenyNode proteo = datedTip( "Proteobacteria", 0 );
        final PhylogenyNode firmi = datedTip( "Firmicutes", 0 );
        final PhylogenyNode eury = datedTip( "Euryarchaeota", 0 );
        final PhylogenyNode cren = datedTip( "Crenarchaeota", 0 );
        final PhylogenyNode plants = datedTip( "Plantae", 0 );
        final PhylogenyNode animals = datedTip( "Animalia", 0 );
        final PhylogenyNode fungi = datedTip( "Fungi", 0 );
        final PhylogenyNode gracilicutes = datedNode( "", 3000, proteo, firmi );
        final PhylogenyNode bacteria = datedNode( "Bacteria", 3400, cyano, gracilicutes );
        final PhylogenyNode archaea = datedNode( "Archaea", 3200, eury, cren );
        final PhylogenyNode opistho = datedNode( "Opisthokonta", 1100, fungi, animals );
        final PhylogenyNode eukaryota = datedNode( "Eukaryota", 1800, plants, opistho );
        final PhylogenyNode neomura = datedNode( "", 3500, archaea, eukaryota );
        final PhylogenyNode luca = datedNode( "LUCA", 3800, bacteria, neomura );
        setTimeBranchLengths( luca, 3800 );
        final Phylogeny phy = tree( luca, "Tree of life (deep time, demo)",
                                    "A schematic, time-calibrated tree of the three domains of life (ages in Ma), with "
                                            + "LUCA near 3.8 Ga in the Archean and the crown eukaryotes in the "
                                            + "Proterozoic. Turn on Settings > Overlays > Time axis: Geologic to draw "
                                            + "the coloured ICS geologic axis; because the tree reaches deep time it "
                                            + "adapts to the coarse band pair (Eon over Era), so the Precambrian "
                                            + "(Archean, Proterozoic) is banded rather than blank. Extant tips at 0 Ma "
                                            + "reach the present. Schematic (rough molecular-clock ages), not a "
                                            + "rigorous phylogeny." );
        phy.setDistanceUnit( "My" );
        return phy;
    }

    /** A schematic, time-calibrated SARS-CoV-2 phylodynamic tree with TIP DATES as calendar years (2019.98 .. 2022.5),
     *  so the CALENDAR (absolute-date) time axis maps the tree to calendar time. Non-ultrametric (tips sampled at
     *  different dates) -- the tip-dated case the calendar axis targets. */
    private static Phylogeny sarsCov2TimeTree() {
        final PhylogenyNode wuhan = calTip( "Wuhan-Hu-1", 2019.98 );
        final PhylogenyNode early = calTip( "B.1 (early 2020)", 2020.2 );
        final PhylogenyNode alpha = calTip( "Alpha (B.1.1.7)", 2020.95 );
        final PhylogenyNode delta = calTip( "Delta (B.1.617.2)", 2021.5 );
        final PhylogenyNode ba1 = calTip( "Omicron BA.1", 2021.95 );
        final PhylogenyNode ba2 = calTip( "Omicron BA.2", 2022.3 );
        final PhylogenyNode ba5 = calTip( "Omicron BA.5", 2022.5 );
        final PhylogenyNode ba2ba5 = calNode( "", 2022.0, ba2, ba5 );
        final PhylogenyNode omicron = calNode( "Omicron", 2021.0, ba1, ba2ba5 );
        final PhylogenyNode delta_omi = calNode( "", 2020.5, delta, omicron );
        final PhylogenyNode variants = calNode( "", 2020.3, alpha, delta_omi );
        final PhylogenyNode post_wuhan = calNode( "", 2020.0, early, variants );
        final PhylogenyNode root = calNode( "SARS-CoV-2 MRCA", 2019.9, wuhan, post_wuhan );
        setCalendarBranchLengths( root, 2019.9 );
        final Phylogeny phy = tree( root, "SARS-CoV-2 time tree (demo)",
                                    "A schematic, time-calibrated SARS-CoV-2 phylodynamic tree: the tips are named "
                                            + "lineages/variants with their sampling dates as calendar years (Wuhan-Hu-1 "
                                            + "late 2019 through the Omicron sub-lineages in 2022), so the tree is "
                                            + "TIP-DATED (non-ultrametric). Turn on Settings > Overlays > Time axis: "
                                            + "Calendar to draw the labelled calendar-year axis (the most-recent tip = "
                                            + "the present is derived automatically). Works in every layout, including "
                                            + "concentric year rings in the circular view. Schematic, not a rigorous "
                                            + "phylogeny." );
        phy.setDistanceUnit( "years" );
        return phy;
    }

    private static PhylogenyNode calTip( final String name, final double year ) {
        final PhylogenyNode n = leaf( name );
        n.getNodeData().setDate( new org.forester.phylogeny.data.Date( "", java.math.BigDecimal.valueOf( year ), null,
                null, "year" ) );
        return n;
    }

    private static PhylogenyNode calNode( final String name, final double year, final PhylogenyNode... kids ) {
        final PhylogenyNode n = new PhylogenyNode();
        n.setName( name );
        n.getNodeData().setDate( new org.forester.phylogeny.data.Date( "", java.math.BigDecimal.valueOf( year ), null,
                null, "year" ) );
        for ( final PhylogenyNode k : kids ) {
            n.addAsChild( k );
        }
        return n;
    }

    /** Sets each node's branch length to (node calendar year - parent calendar year), so distance-from-root == elapsed
     *  calendar time (a proper tip-dated time phylogram). */
    private static void setCalendarBranchLengths( final PhylogenyNode node, final double parent_year ) {
        final double year = node.getNodeData().getDate().getValue().doubleValue();
        node.setDistanceToParent( year - parent_year );
        for ( int i = 0; i < node.getNumberOfDescendants(); ++i ) {
            setCalendarBranchLengths( node.getChildNode( i ), year );
        }
    }

    private static PhylogenyNode datedTip( final String name, final double age_ma ) {
        final PhylogenyNode n = leaf( name );
        n.getNodeData().setDate( new org.forester.phylogeny.data.Date( "", java.math.BigDecimal.valueOf( age_ma ),
                null, null, "mya" ) );
        return n;
    }

    private static PhylogenyNode datedNode( final String name, final double age_ma, final PhylogenyNode... kids ) {
        final PhylogenyNode n = new PhylogenyNode();
        n.setName( name );
        n.getNodeData().setDate( new org.forester.phylogeny.data.Date( "", java.math.BigDecimal.valueOf( age_ma ),
                null, null, "mya" ) );
        for ( final PhylogenyNode k : kids ) {
            n.addAsChild( k );
        }
        return n;
    }

    /** A fossil tip placed at {@code placement_ma} (its point age on the time axis) carrying a stratigraphic RANGE as a
     *  phyloXML date value + min (LAD, youngest) + max (FAD, oldest) -- what the Fossil Range Bar spans. */
    private static PhylogenyNode fossilTip( final String name, final double placement_ma, final double fad_ma,
                                            final double lad_ma ) {
        final PhylogenyNode n = leaf( name );
        n.getNodeData().setDate( new org.forester.phylogeny.data.Date( "", java.math.BigDecimal.valueOf( placement_ma ),
                java.math.BigDecimal.valueOf( lad_ma ), java.math.BigDecimal.valueOf( fad_ma ), "mya" ) );
        return n;
    }

    /** Sets each node's branch length to (parent age - node age), so distance-from-root == elapsed time. */
    private static void setTimeBranchLengths( final PhylogenyNode node, final double parent_age_ma ) {
        final double age = node.getNodeData().getDate().getValue().doubleValue();
        node.setDistanceToParent( parent_age_ma - age );
        for ( int i = 0; i < node.getNumberOfDescendants(); ++i ) {
            setTimeBranchLengths( node.getChildNode( i ), age );
        }
    }

    /** An internal clade node with a branch length (My) and a phyloXML date: point age + its 95% interval (My). */
    private static PhylogenyNode hpdClade( final double branch_length, final int age, final int hpd_min,
                                           final int hpd_max, final PhylogenyNode... kids ) {
        final PhylogenyNode n = clade( branch_length, kids );
        n.getNodeData().setDate( new org.forester.phylogeny.data.Date( "", java.math.BigDecimal.valueOf( age ),
                java.math.BigDecimal.valueOf( hpd_min ), java.math.BigDecimal.valueOf( hpd_max ), "mya" ) );
        return n;
    }

    // ----- "Domain Architectures": a small protein-family phylogram; each tip carries a sequence with a Pfam-style
    //       domain architecture (colored boxes along the protein). Load -> view as phylogram -> Display Data: Domain
    //       Architectures. Also works in a vertical orientation (root at top/bottom): each tip's architecture becomes a
    //       vertical bar hanging off the tip.
    private static Phylogeny domainArchitecturesTree() {
        final PhylogenyNode root = clade( 0,
                clade( 0.15,
                       domainLeaf( "kinase_a", 0.22, 500, dom( "SH3", 10, 60 ), dom( "SH2", 75, 165 ),
                                   dom( "Pkinase", 185, 445 ) ),
                       domainLeaf( "kinase_b", 0.30, 450, dom( "SH2", 20, 110 ), dom( "Pkinase", 130, 400 ) ),
                       domainLeaf( "kinase_c", 0.26, 470, dom( "PH", 15, 120 ), dom( "Pkinase", 145, 410 ) ) ),
                clade( 0.12,
                       domainLeaf( "adaptor_d", 0.18, 300, dom( "SH3", 5, 55 ), dom( "SH3", 70, 120 ),
                                   dom( "SH2", 140, 235 ) ),
                       domainLeaf( "kinase_e", 0.34, 430, dom( "Pkinase", 30, 300 ), dom( "SAM", 330, 400 ) ),
                       domainLeaf( "receptor_f", 0.28, 650, dom( "Ig", 20, 110 ), dom( "Ig", 130, 220 ),
                                   dom( "Pkinase", 360, 630 ) ) ) );
        return tree( root, "Domain architectures (demo)",
                     "Synthetic protein-family phylogram; each tip carries a sequence with a Pfam-style domain "
                             + "architecture. View as a phylogram and turn on Display Data: Domain Architectures. Also "
                             + "works in a vertical orientation (root at top/bottom), where each tip's architecture "
                             + "becomes a vertical bar." );
    }

    /** A leaf carrying a sequence with a domain architecture of {@code total_length} amino acids. */
    private static PhylogenyNode domainLeaf( final String name, final double bl, final int total_length,
                                             final ProteinDomain... domains ) {
        final PhylogenyNode n = blLeaf( name, bl );
        final List<PhylogenyData> ds = new ArrayList<>();
        for( final ProteinDomain d : domains ) {
            ds.add( d );
        }
        final Sequence seq = new Sequence();
        seq.setName( name );
        seq.setDomainArchitecture( new DomainArchitecture( ds, total_length ) );
        n.getNodeData().addSequence( seq );
        return n;
    }

    /**
     * A protein domain with a strong (well below the default 1e-3 threshold) e-value so it is drawn, and its
     * real Pfam accession, which is what makes the domain's rollover able to link out to its Pfam entry.
     * <p>
     * The accessions were read out of Pfam 38.0 rather than remembered. The DRAWN names are the colloquial
     * ones a biologist says -- SH3, SAM, Ig -- while Pfam's own names for those entries are SH3_1, SAM_1 and
     * ig; the accession is what identifies the entry, so the two need not match.
     */
    private static final java.util.Map<String, String> PFAM_ACCESSIONS = java.util.Map.of( "SH3",
                                                                                           "PF00018",
                                                                                           "SH2",
                                                                                           "PF00017",
                                                                                           "Pkinase",
                                                                                           "PF00069",
                                                                                           "PH",
                                                                                           "PF00169",
                                                                                           "SAM",
                                                                                           "PF00536" );
    // "Ig" deliberately has NO accession, which gives the demo both halves of the pair: five domains that
    // link straight to their Pfam entry and one that can only be looked up by name. It is also the honest
    // answer -- Pfam has both "ig" (PF00047) and "I-set" (PF07679), so "Ig" does not identify one entry.

    private static ProteinDomain dom( final String name, final int from, final int to ) {
        final String acc = PFAM_ACCESSIONS.get( name );
        return ( acc == null ) ? new ProteinDomain( name, from, to, 1e-6 )
                               : new ProteinDomain( name, from, to, acc, 1e-6 );
    }

    // ----- "Heat map matrix": each tip carries a row of numeric values across six samples (s1..s6). Add s1..s6 as
    //       "Heat map (matrix)" annotation columns -> ONE shared color scale across the whole grid (a clustergram).
    private static Phylogeny heatmapMatrixTree() {
        final PhylogenyNode root = clade( 0.0,
                clade( 0.10, matrixLeaf( "gene_A", 0.20, 8, 2, 1, 0, 3, 1 ),
                       matrixLeaf( "gene_B", 0.25, 9, 3, 2, 1, 4, 0 ) ),
                clade( 0.12, matrixLeaf( "gene_C", 0.18, 1, 7, 8, 2, 0, 1 ),
                       clade( 0.10, matrixLeaf( "gene_D", 0.15, 0, 6, 9, 3, 1, 2 ),
                              matrixLeaf( "gene_E", 0.20, 2, 5, 7, 4, 0, 1 ) ) ),
                clade( 0.15, matrixLeaf( "gene_F", 0.22, 3, 1, 0, 8, 9, 6 ),
                       matrixLeaf( "gene_G", 0.19, 2, 0, 1, 7, 8, 9 ),
                       matrixLeaf( "gene_H", 0.21, 4, 2, 0, 6, 7, 8 ) ) );
        return tree( root, "Heat map matrix (demo)",
                     "Synthetic tree where each tip carries an abundance value across six samples (s1..s6). View as a "
                             + "phylogram, then Tools > Metadata Fields and add s1..s6 as \"Heat map (matrix)\": "
                             + "they render on ONE shared color scale (a clustergram grid), best in a vertical "
                             + "orientation with Tip Labels Below Columns." );
    }

    /** A leaf carrying numeric sample values s1..sN (as data:s1 .. data:sN properties). */
    private static PhylogenyNode matrixLeaf( final String name, final double bl, final int... samples ) {
        final PhylogenyNode n = blLeaf( name, bl );
        for( int i = 0; i < samples.length; ++i ) {
            num( n, "data:s" + ( i + 1 ), Integer.toString( samples[ i ] ) );
        }
        return n;
    }

    private static PhylogenyNode blLeaf( final String name, final double branch_length ) {
        final PhylogenyNode n = new PhylogenyNode();
        n.setName( name );
        n.setDistanceToParent( branch_length );
        return n;
    }

    // ---- small builders --------------------------------------------------------------------------------------------

    private static PhylogenyNode leaf( final String name ) {
        final PhylogenyNode n = new PhylogenyNode();
        n.setName( name );
        n.setDistanceToParent( 0.02 );
        return n;
    }

    // ---- sequence logo (the conservation track drawn as stacked letters) --------------------------------------

    /**
     * A 12-row alignment designed so that every case the logo has to get right is visible at a glance, and so that
     * the letter heights can be checked against the definition by counting rows in this table rather than by
     * trusting the picture.
     * <p>
     * Written COLUMN BY COLUMN: each entry is one alignment column spelled out over the 12 rows, which is the only
     * way to state exact frequencies. The rows are transposed out of it below.
     */
    private final static String[] LOGO_COLUMNS = {
            "WWWWWWWWWWWW", // fully conserved: one letter filling the band
            "KKKKKKKKKKKK",
            "GGGGGGGGGGGG",
            "YYYYYYYYYYYY",
            "AAAAAAAAASSS", // 9:3 -- a tall letter over a short one
            "LLLLLLIIIVVV", // 6:3:3 -- three letters, two of them tied (and so alphabetical)
            "DDDDDDEEEEEE", // 6:6 -- an even split, drawn as two equal letters
            "CCCCCCCCCCCC",
            "PPPPPP------", // conserved but HALF GAPPED: full letter, half height. The occupancy rule, visible.
            "------------", // all gap: nothing is known, so nothing is drawn (not a zero-height bar)
            "QQQQQQQQQQQQ",
            "FFFFFFFFYYYY", // 8:4
            "ACDEFGHIKLMN", // twelve different residues: 17% of the band split twelve ways, so nothing is legible
            "RSTVWYACDEFG",
            "MMMMMMMMMMMM",
            "EEEEEEEEEEEE" };

    private static Phylogeny sequenceLogoTree() {
        final String[] names = { "Homo_sapiens", "Pan_troglodytes", "Gorilla_gorilla", "Pongo_abelii",
                                 "Macaca_mulatta", "Mus_musculus", "Rattus_norvegicus", "Oryctolagus_cuniculus",
                                 "Bos_taurus", "Canis_lupus", "Gallus_gallus", "Danio_rerio" };
        final PhylogenyNode[] tips = new PhylogenyNode[ names.length ];
        for( int row = 0; row < names.length; ++row ) {
            final StringBuilder seq = new StringBuilder();
            for( final String column : LOGO_COLUMNS ) {
                seq.append( column.charAt( row ) );
            }
            tips[ row ] = alignedLeaf( names[ row ], 0.03 + ( row * 0.01 ), seq.toString() );
        }
        final PhylogenyNode root = clade( 0.0,
                clade( 0.04,
                        clade( 0.03, clade( 0.02, tips[ 0 ], tips[ 1 ] ), clade( 0.02, tips[ 2 ], tips[ 3 ] ) ),
                        clade( 0.03, tips[ 4 ], clade( 0.02, tips[ 5 ], tips[ 6 ] ) ) ),
                clade( 0.05,
                        clade( 0.03, tips[ 7 ], clade( 0.02, tips[ 8 ], tips[ 9 ] ) ),
                        clade( 0.06, tips[ 10 ], tips[ 11 ] ) ) );
        return tree( root, "Sequence logo",
                     "The conservation track drawn as a SEQUENCE LOGO: one stack of letters per alignment column, "
                             + "each letter's height its share of that column's information content, the most "
                             + "frequent residue on top. Choose it under Settings > Overlays > Conservation measure "
                             + "(\"Sequence logo\"), beside the two bar measures. Reading left to right, this "
                             + "12-row alignment shows what the heights mean: four fully conserved columns fill the "
                             + "band with a single letter; a 9:3 column draws a tall letter over a short one; a "
                             + "6:3:3 column draws three, the tied pair alphabetical so that two viewers stack it "
                             + "alike; a 6:6 column draws two of equal height. Column 9 is the one worth pausing "
                             + "on -- every residue present is a P, yet half the rows are gaps, so it is drawn at "
                             + "FULL conservation and HALF height: gaps scale the stack rather than joining it. "
                             + "Column 10 is all gaps and draws nothing at all, because nothing is known about it. "
                             + "Columns 13 and 14 hold twelve different residues each: against a 20-letter alphabet "
                             + "that still leaves 17% of the band, but spread over twelve letters none of them is "
                             + "legible -- which is what \"no consensus here\" should look like. Like the "
                             + "bars, the logo is computed over every tip of the tree shown: enter a subtree and it "
                             + "re-scores for that subtree, collapse a clade and it stays as it is." );
    }

    // ---- sequence alignment (embedded aligned mol_seqs; shown with Settings -> Overlays -> Sequence Alignment) ------

    private static Phylogeny alignmentTree() {
        final String base = "MKTAYIAKQR-QISFVKSHFSRQLEERLGLIEVQ"; // 34 columns, one aligned gap (protein)
        final Phylogeny phy = new Phylogeny();
        phy.setName( "Sequence Alignment" );
        phy.setDescription( "Synthetic 34-column protein alignment (one aligned gap) beside a six-tip tree. Turn it on "
                + "with Settings > Overlays > Sequence Alignment. HOVER A RESIDUE for its alignment column, its number "
                + "within that sequence's own ungapped residues, its full name and physico-chemical class, and its "
                + "Kyte-Doolittle hydropathy -- the column number is a property of the alignment, the residue number "
                + "is the coordinate that maps back onto the real protein. Under the alignment, the CONSERVATION "
                + "TRACK shows a bar per column and the consensus residue beneath it, scored over every tip of "
                + "the tree shown: enter a subtree and it re-scores, collapse a clade and only its caption changes, to say "
                + "how many of the sequences are in collapsed clades. Switch between consensus "
                + "identity and information content under Settings > Overlays > Conservation measure." );
        phy.setRoot( clade( 0.0,
                clade( 0.05,
                        alignedLeaf( "Human", 0.03, base ),
                        alignedLeaf( "Chimp", 0.03, sub( base, 24, 'D' ) ) ),
                clade( 0.05,
                        alignedLeaf( "Gorilla", 0.04, sub( base, 12, 'V' ) ),
                        clade( 0.04,
                                alignedLeaf( "Mouse", 0.06, sub( sub( base, 20, 'K' ), 24, 'D' ) ),
                                clade( 0.03,
                                        alignedLeaf( "Chicken", 0.08, sub( sub( base, 3, 'G' ), 25, 'K' ) ),
                                        alignedLeaf( "Frog", 0.09, sub( sub( base, 2, 'S' ), 30, 'V' ) ) ) ) ) ) );
        phy.setRooted( true );
        phy.externalNodesHaveChanged();
        return phy;
    }

    /**
     * "Tree share": every track at once on ONE tree -- long tip labels, a domain architecture and an aligned
     * sequence on each tip, plus a Color-by legend. Each of those reserves width, and before the width budget
     * they reserved it independently, each capped against the WHOLE panel: the caps summed past 100% and the
     * tree -- which was simply whatever was left -- got a NEGATIVE width and drew as a single vertical line.
     */
    private static Phylogeny crowdedTracksTree() {
        final String base = "MKQLEDPFGH-WYVASTMKQIEDPFGYWYVAST"; // 33 columns, one aligned gap
        final String[] names = { "Homo_sapiens_SRC_kinase_isoform_X1_preproprotein",
                                 "Pan_troglodytes_SRC_kinase_isoform_X1_preproprotein",
                                 "Mus_musculus_Src_kinase_isoform_X2_preproprotein",
                                 "Gallus_gallus_SRC_kinase_predicted_preproprotein",
                                 "Xenopus_tropicalis_src_kinase_transcript_variant_2",
                                 "Danio_rerio_src_kinase_isoform_X1_partial_cds",
                                 "Branchiostoma_floridae_ABL_kinase_predicted_protein",
                                 "Nematostella_vectensis_ABL_kinase_partial_preproprotein" };
        final String[] families = { "SRC", "SRC", "SRC", "SRC", "SRC", "SRC", "ABL", "ABL" };
        final PhylogenyNode[] tips = new PhylogenyNode[ names.length ];
        for( int i = 0; i < names.length; ++i ) {
            // Domains from the verified PFAM_ACCESSIONS table -- a demo must not carry an accession nobody looked
            // up -- plus "Ig", which deliberately has none, so this tree shows both rollover routes as the
            // domain demo does (and a fourth domain makes the track a real competitor for the width).
            final PhylogenyNode n = domainLeaf( names[ i ], 0.05 + ( i * 0.02 ), 520,
                                                dom( "SH3", 15, 70 ), dom( "SH2", 85, 175 ),
                                                dom( "Pkinase", 195, 410 ), dom( "Ig", 425, 505 ) );
            final Sequence s = n.getNodeData().getSequence();
            s.setMolecularSequence( sub( base, i % base.length(), "ACDEFGHIK".charAt( i % 9 ) ) );
            s.setMolecularSequenceAligned( true );
            cat( n, "demo:family", families[ i ] );
            tips[ i ] = n;
        }
        final PhylogenyNode root = clade( 0,
                clade( 0.06, clade( 0.04, tips[ 0 ], tips[ 1 ] ), clade( 0.05, tips[ 2 ], tips[ 3 ] ) ),
                clade( 0.07, clade( 0.05, tips[ 4 ], tips[ 5 ] ), clade( 0.06, tips[ 6 ], tips[ 7 ] ) ) );
        return tree( root, "Crowded tracks (Tree share)",
                     "Every width-hungry track at once: long tip labels, a domain architecture per tip, an aligned "
                             + "sequence and a Color-by legend. The tree is allocated its share of the width FIRST "
                             + "and the tracks divide what is left, so it stays a tree instead of being squeezed to "
                             + "the line it used to collapse to. Drag the CONTROL PANEL's \"Tree share\" slider "
                             + "(under Node size) to re-divide it: the alignment is the elastic track and gives way "
                             + "first, while the labels, the clade bands and the legend column are never shaved -- "
                             + "half a legend still covers what it was meant to stand clear of. Switch OFF "
                             + "\"Shorten Labels\" to see the labels compete at full length -- it is on by "
                             + "default, so they open abbreviated. The domain track's two width buttons trade against the "
                             + "alignment through the same budget. Works in every "
                             + "display type: the rectangular layouts divide the depth WIDTH, the circular one the "
                             + "tip-ring RADIUS, the unrooted one its fan spread." );
    }

    // Unequal, but never shorter than two thirds of the longest: a number rides its spoke's MIDPOINT, so every tip
    // -- and the label beside it -- then sits farther out than any neighbour's number, and the demo shows the
    // branch rule alone rather than a number over a tip label (measured with 0.25..0.6: 58 px of number ink on a
    // neighbouring short spoke's label).
    private static final double[] LENGTHS = { 0.4, 0.6, 0.45, 0.55, 0.5, 0.42, 0.58 };

    /**
     * The pair for "a tip label never lies across another" (the radial layouts): a radiation of NAMED lineages. A
     * dozen of equal length have room along their spokes in both radial layouts. Ninety-six of alternating short
     * and long length crowd in UNROOTED, where a label sits at its own tip: the short tips are a third of the way
     * out, where neighbouring spokes are closer than a label is tall, so those labels can only be drawn across a
     * neighbour's and "Auto-hide Labels" drops them, keeping the long tips' at the rim. In CIRCULAR every label
     * rides the outer ring at even spacing, so at that window the same tree crowds nowhere there -- which is
     * itself the point of the ring; a ring tighter than a name is tall (measured: a 450 x 450 export) crowds too,
     * and the same rule thins it. The two files differ in nothing but the count and the lengths.
     */
    private static Phylogeny radialLabelsTree( final int tips, final boolean fits ) {
        final PhylogenyNode root = new PhylogenyNode();
        for( int i = 0; i < tips; ++i ) {
            root.addAsChild( blLeaf( "lineage_" + ( i + 1 ), fits ? 0.5 : ( ( ( i % 2 ) == 0 ) ? 0.2 : 0.6 ) ) );
        }
        final String shape = tips + " named lineages radiating from one node. Switch to the UNROOTED layout: ";
        return tree( root, fits ? "Radial tip labels: room for every one (" + tips + " lineages)"
                                : "Radial tip labels: crowded (" + tips + " lineages)",
                     fits ? shape + "every name rides its own spoke and none of the " + tips + " is hidden. Compare "
                             + "radial-labels-crowded.xml, eight times the lineages at two lengths."
                          : shape + "the short lineages end a third of the way out, where neighbouring spokes are "
                             + "closer together than a name is tall, so their names could only be drawn ACROSS a "
                             + "neighbour's. \"Auto-hide Labels\" (on by default) draws a name only where no name "
                             + "already drawn is in its way, first come, so the long lineages' names at the rim stay "
                             + "and the crowded ones are dropped (at a 1100x850 window 72 of the 96 names are drawn and 24 hidden); switch it off to see them all, "
                             + "printed through each other, or zoom in (Y+) and watch them return as the fan opens. "
                             + "In the CIRCULAR layout every name rides the outer ring at even spacing, so at that "
                             + "window this same tree crowds nowhere there; shrink the window until the ring is tighter "
                             + "than a name is tall and the same rule thins the ring too. Compare radial-labels-fit.xml." );
    }

    /**
     * The pair for "a branch number never lies across a branch that is not its own" (the radial layouts): an
     * explosive radiation -- one node, {@code tips} branches of unequal length -- which in the UNROOTED layout is a
     * fan of spokes a few degrees apart. With ten spokes every branch-length number has room; with three times
     * as many, the spokes are closer at a short spoke's midpoint than the number is tall, so those numbers could
     * only be placed across a neighbour's spoke and "Auto-hide Labels" drops them, while the long spokes carry
     * their numbers farther out, where the fan has opened up, and keep them. The lengths are UNEQUAL for exactly
     * that reason: a star of equal spokes tips from every number fitting to none fitting all at once (measured: 72
     * equal spokes at a 900x600 window, 72 refused), and a demo of a rule that keeps some and drops some has to
     * show both. The two files differ in nothing but the count.
     */
    private static Phylogeny radialNumbersTree( final int tips, final boolean fits ) {
        final PhylogenyNode root = new PhylogenyNode();
        for( int i = 0; i < tips; ++i ) {
            // seven lengths, cycling: neighbouring spokes carry their numbers at different radii
            root.addAsChild( blLeaf( "radiation_tip_" + ( i + 1 ), LENGTHS[ i % LENGTHS.length ] ) );
        }
        final String shape = tips + " lineages radiating from one node -- a hard polytomy, the shape of an "
                + "explosive radiation. Switch to the UNROOTED layout and turn on \"Branch Lengths\": ";
        return tree( root, fits ? "Radial branch numbers: room for every one (" + tips + " spokes)"
                                : "Radial branch numbers: crowded (" + tips + " spokes)",
                     fits ? shape + "every number sits beside its own spoke and none of the " + tips + " is dropped, "
                             + "because with this few spokes no number reaches a neighbour's. Compare "
                             + "radial-numbers-crowded.xml, the same radiation with three times the lineages."
                          : shape + "at a SHORT spoke's midpoint the neighbouring spokes are closer together than "
                             + "the number is tall, so that number could only be drawn ACROSS a neighbour's spoke -- "
                             + "where it would read as that branch's length. \"Auto-hide Labels\" (on by default) "
                             + "drops exactly those and keeps the rest, which ride the LONG spokes farther out where "
                             + "the fan has opened up (at a 900x600 window fewer than half of the 32 are drawn, all of them on the longer spokes; the others are dropped where they would cross a spoke or another number); switch it off to see every number drawn and the "
                             + "crossings it was hiding, or zoom in (Y+) and watch them return as the spokes "
                             + "spread apart. A branch is an obstacle to a number just as another number is, and "
                             + "nothing is hidden unless a line really runs through the ink. Compare "
                             + "radial-numbers-fit.xml, the same radiation with ten lineages." );
    }

    /**
     * The pair for "a branch number gives way to a tip name" (rectangular, root at the left; Christian, 2026-12-04):
     * sixteen pairs of sequences, each pair on a branch carrying two support values and a length. Where that branch
     * is far shorter than the numbers written on it (0.004 -- a pair of near-identical isolates), the support values
     * under it run into the lower sequence's name and the branch length above it into the upper one's, and
     * "Auto-hide Labels" leaves those numbers out; in the twin the same sixteen branches are 0.4 long, hold their
     * numbers, and every one is drawn. The two files differ in nothing but those sixteen lengths.
     */
    private static Phylogeny numbersAndNamesTree( final boolean gives_way ) {
        final PhylogenyNode root = new PhylogenyNode();
        for( int i = 0; i < 16; ++i ) {
            final PhylogenyNode pair = conf( clade( gives_way ? 0.004 : 0.4, blLeaf( "isolate_" + ( i + 1 ) + "a_spring", 0.002 ),
                                                    blLeaf( "isolate_" + ( i + 1 ) + "b_autumn", 0.003 ) ), 71 + i );
            pair.getBranchData().addConfidence( new Confidence( 60 + i, "jackknife" ) );
            root.addAsChild( clade( 0.6 + ( ( i % 5 ) * 0.07 ), pair ) );
        }
        final String shape = "Sixteen pairs of isolates; the branch above each pair carries two support values "
                + "(bootstrap/jackknife, written under it) and a length (\"Branch Length Values\", written above it). ";
        return tree( root, gives_way ? "Branch numbers give way to tip names (short branches)"
                                     : "Branch numbers keep their place (long branches)",
                     gives_way ? shape + "Here that branch is 0.004 long -- a few pixels, a tenth of the width of its "
                             + "numbers -- so the support values would run into the lower isolate's name and the length "
                             + "into the upper one's. With \"Auto-hide Labels\" on (the default) a number whose ink "
                             + "would meet a tip name is left out, as it is in the circular and unrooted layouts: a "
                             + "name is never printed through. Switch \"Auto-hide Labels\" off to see every number "
                             + "drawn and what it was hiding; zoom in (Y+) and the numbers return as the rows part. A "
                             + "number that only comes close -- a tip's own branch length, written above its branch "
                             + "-- stays. Compare numbers-keep-their-place.xml, the same tree with those branches long."
                               : shape + "Here that branch is 0.4 long and holds its numbers clear of the names, so "
                                       + "every one is drawn, with \"Auto-hide Labels\" on or off. Compare "
                                       + "numbers-give-way.xml, the same tree with those sixteen branches 0.004 long." );
    }

    /**
     * "Auto-hide crowded data": a NEST of near-zero-length internal branches, each carrying a bootstrap value --
     * a polytomy resolved arbitrarily, which is what real consensus trees look like. Their support numbers are
     * drawn centred on their branches, so on a branch a fraction of a pixel wide every one of them lands on top
     * of its neighbours. Contrast the two well-separated clades at the bottom, whose numbers have room.
     */
    private static Phylogeny zeroLengthNestTree() {
        PhylogenyNode cursor = clade( 0.02, conf( blLeaf( "outgroup", 0.45 ), 100 ) );
        final PhylogenyNode root = cursor;
        // 60 deep, NOT a dozen: the numbers only actually collide once the rows are closer than a line of text,
        // and at a normal window a 17-tip tree leaves them ~35 px apart -- a demo of crowding that does not crowd.
        // MEASURED on the generated file at 900x600: 0 of 16 numbers suppressed at the original 17 tips; here
        // 30 of 41 numbers and, with size-scaled support dots, about half of the 61 symbols (28 to 30 over a
        // window 20 px either side), all of them back when "Auto-hide Labels" is switched off. DemoReadmeCountsTest.
        for( int i = 0; i < 60; ++i ) {
            final PhylogenyNode inner = clade( 0.0004,
                                               conf( blLeaf( "nested_tip_" + ( i + 1 ), 0.40 ), 41 + ( i % 55 ) ) );
            conf( inner, 30 + ( i % 68 ) );
            cursor.addAsChild( inner );
            cursor = inner;
        }
        // ...and a pair of ordinary, well-separated branches: their numbers are never in anyone's way, so they
        // stay drawn however crowded the nest above is -- and so does the ZERO-length branch below them, because
        // nothing is beside it. Zero is a value, not an absence.
        cursor.addAsChild( conf( blLeaf( "roomy_tip_a", 0.35 ), 97 ) );
        cursor.addAsChild( conf( clade( 0.0, blLeaf( "zero_branch_tip_a", 0.30 ),
                                        blLeaf( "zero_branch_tip_b", 0.30 ) ), 88 ) );
        return tree( root, "Auto-hide crowded data (zero-length nest)",
                     "Sixty internal branches of essentially no length, each carrying a bootstrap value -- an "
                             + "arbitrarily resolved polytomy, the shape real consensus trees have. A support "
                             + "number is drawn CENTRED on its branch, so here each one reaches far past both ends "
                             + "and lands on its neighbours. With \"Auto-hide Labels\" on (the default) a number "
                             + "is drawn only where nothing already drawn is in its way, and the support SYMBOLS "
                             + "are thinned the same way -- never shrunk, because in the size-scaled mode a "
                             + "symbol's diameter IS its value. Switch the checkbox off to draw every number and "
                             + "see what it is hiding (at a 900x600 window 30 of the 41 numbers are dropped, and "
                             + "with \"Show support as: size-scaled dots\" about half of the 61 symbols), or zoom in "
                             + "(Y+) and watch them come back as room appears -- "
                             + "nothing is hidden except where something already drawn is in the way. The branch "
                             + "of length EXACTLY zero near the bottom is the reason the rule asks about overlap "
                             + "rather than about branch length: give it room (zoom in, or switch auto-hide off) "
                             + "and its number is drawn like any other, because a missing number would claim "
                             + "there is no value where one was measured." );
    }

    private static PhylogenyNode alignedLeaf( final String name, final double branch_length, final String aligned_seq ) {
        final PhylogenyNode n = blLeaf( name, branch_length );
        final Sequence s = new Sequence();
        s.setMolecularSequence( aligned_seq );
        s.setMolecularSequenceAligned( true );
        n.getNodeData().addSequence( s );
        return n;
    }

    /** {@code s} with the character at {@code i} replaced by {@code c} (same length -- keeps the alignment rectangular). */
    private static String sub( final String s, final int i, final char c ) {
        final char[] a = s.toCharArray();
        a[ i ] = c;
        return new String( a );
    }

    private static PhylogenyNode clade( final double branch_length, final PhylogenyNode... children ) {
        final PhylogenyNode n = new PhylogenyNode();
        n.setDistanceToParent( branch_length );
        for( final PhylogenyNode child : children ) {
            n.addAsChild( child );
        }
        return n;
    }

    private static void num( final PhylogenyNode n, final String ref, final String value ) {
        addProperty( n, ref, value, NUM );
    }

    private static void cat( final PhylogenyNode n, final String ref, final String value ) {
        addProperty( n, ref, value, TEXT );
    }

    private static void addProperty( final PhylogenyNode n, final String ref, final String value,
                                     final String datatype ) {
        PropertiesList pl = n.getNodeData().getProperties();
        if ( pl == null ) {
            pl = new PropertiesList();
            n.getNodeData().setProperties( pl );
        }
        pl.addProperty( new Property( ref, value, "", datatype, AppliesTo.NODE ) );
    }

    private static void taxon( final PhylogenyNode n, final String scientific_name, final String rank )
            throws PhyloXmlDataFormatException {
        final Taxonomy t = new Taxonomy();
        t.setScientificName( scientific_name );
        t.setRank( rank );
        n.getNodeData().setTaxonomy( t );
    }


    // ----- "Animal tree of life (sponges to mammals)": a 25-tip backbone of the Metazoa, built specifically for
    //       NESTED clade annotation. Every internal clade is annotated at PHYLUM, CLASS or ORDER, which is exactly the
    //       three-rank ladder "Annotate Clades by Rank" can draw at once (genus/family/order is the equivalent inside a
    //       single order -- see the bat demo). All offline: no database lookup is needed at any of the three ranks.
    //
    //       TOPOLOGY: the backbone follows the standard Bilateria split (Protostomia = Ecdysozoa + Spiralia,
    //       Deuterostomia = Echinodermata + Chordata). The one genuinely CONTESTED node is the animal root: this tree
    //       places Ctenophora as sister to all other animals, following the chromosome-scale synteny evidence of
    //       Schultz et al. (2023, Nature 618:110-117), but the competing Porifera-sister hypothesis is very much alive
    //       -- later modelling work continues to favour it -- so that node should be read as unresolved, and the tree's
    //       description says so. Branch lengths are illustrative, not estimated.
    private static Phylogeny animalTreeOfLife() throws PhyloXmlDataFormatException {
        // --- Ctenophora: comb jellies (placed sister to the rest here; see the note above) ---
        final PhylogenyNode ctenophora = namedClade( 0.10, "Ctenophora", "phylum",
                namedClade( 0.06, "Tentaculata", "class",
                        namedClade( 0.05, "Cydippida", "order",
                                animalTip( "Sea gooseberry", "Pleurobrachia bachei" ) ),
                        namedClade( 0.05, "Lobata", "order",
                                animalTip( "Warty comb jelly", "Mnemiopsis leidyi" ) ) ) );

        // --- Porifera: sponges ---
        final PhylogenyNode porifera = namedClade( 0.09, "Porifera", "phylum",
                namedClade( 0.06, "Demospongiae", "class",
                        namedClade( 0.05, "Haplosclerida", "order",
                                animalTip( "Great Barrier Reef sponge", "Amphimedon queenslandica" ) ) ),
                namedClade( 0.06, "Calcarea", "class",
                        namedClade( 0.05, "Leucosolenida", "order",
                                animalTip( "Calcareous sponge", "Sycon ciliatum" ) ) ) );

        // --- Cnidaria: corals, hydras, jellyfish ---
        final PhylogenyNode cnidaria = namedClade( 0.07, "Cnidaria", "phylum",
                namedClade( 0.05, "Anthozoa", "class",
                        namedClade( 0.04, "Scleractinia", "order",
                                animalTip( "Staghorn coral", "Acropora digitifera" ) ) ),
                namedClade( 0.05, "Hydrozoa", "class",
                        namedClade( 0.04, "Anthoathecata", "order",
                                animalTip( "Freshwater hydra", "Hydra vulgaris" ) ) ) );

        // --- Ecdysozoa: the moulting animals ---
        final PhylogenyNode arthropoda = namedClade( 0.06, "Arthropoda", "phylum",
                namedClade( 0.04, "Insecta", "class",
                        namedClade( 0.04, "Diptera", "order",
                                animalTip( "Fruit fly", "Drosophila melanogaster" ) ),
                        namedClade( 0.04, "Hymenoptera", "order",
                                animalTip( "Western honey bee", "Apis mellifera" ) ) ),
                namedClade( 0.05, "Arachnida", "class",
                        namedClade( 0.04, "Araneae", "order",
                                animalTip( "Common house spider", "Parasteatoda tepidariorum" ) ) ) );
        final PhylogenyNode nematoda = namedClade( 0.09, "Nematoda", "phylum",
                namedClade( 0.05, "Chromadorea", "class",
                        namedClade( 0.05, "Rhabditida", "order",
                                animalTip( "Roundworm", "Caenorhabditis elegans" ),
                                animalTip( "Nematode", "Pristionchus pacificus" ) ) ) );
        final PhylogenyNode ecdysozoa = clade( 0.04, arthropoda, nematoda );

        // --- Spiralia (Lophotrochozoa): molluscs and annelids ---
        final PhylogenyNode mollusca = namedClade( 0.06, "Mollusca", "phylum",
                namedClade( 0.05, "Gastropoda", "class",
                        namedClade( 0.04, "Patellogastropoda", "order",
                                animalTip( "Owl limpet", "Lottia gigantea" ) ) ),
                namedClade( 0.05, "Bivalvia", "class",
                        namedClade( 0.04, "Ostreida", "order",
                                animalTip( "Pacific oyster", "Magallana gigas" ) ) ) );
        final PhylogenyNode annelida = namedClade( 0.06, "Annelida", "phylum",
                namedClade( 0.05, "Polychaeta", "class",
                        namedClade( 0.04, "Capitellida", "order",
                                animalTip( "Bristle worm", "Capitella teleta" ) ) ),
                namedClade( 0.05, "Clitellata", "class",
                        namedClade( 0.04, "Rhynchobdellida", "order",
                                animalTip( "Freshwater leech", "Helobdella robusta" ) ) ) );
        final PhylogenyNode spiralia = clade( 0.04, mollusca, annelida );
        final PhylogenyNode protostomia = clade( 0.04, ecdysozoa, spiralia );

        // --- Deuterostomia: echinoderms and chordates ---
        final PhylogenyNode echinodermata = namedClade( 0.07, "Echinodermata", "phylum",
                namedClade( 0.05, "Echinoidea", "class",
                        namedClade( 0.04, "Camarodonta", "order",
                                animalTip( "Purple sea urchin", "Strongylocentrotus purpuratus" ) ) ),
                namedClade( 0.05, "Asteroidea", "class",
                        namedClade( 0.04, "Forcipulatida", "order",
                                animalTip( "Common starfish", "Asterias rubens" ) ) ) );
        final PhylogenyNode mammalia = namedClade( 0.03, "Mammalia", "class",
                namedClade( 0.03, "Monotremata", "order",
                        animalTip( "Platypus", "Ornithorhynchus anatinus" ) ),
                clade( 0.01,
                        namedClade( 0.03, "Rodentia", "order",
                                animalTip( "House mouse", "Mus musculus" ) ),
                        clade( 0.01,
                                namedClade( 0.03, "Primates", "order",
                                        animalTip( "Human", "Homo sapiens" ) ),
                                namedClade( 0.03, "Carnivora", "order",
                                        animalTip( "Dog", "Canis lupus familiaris" ) ) ) ) );
        final PhylogenyNode amniota = clade( 0.02, mammalia,
                namedClade( 0.04, "Aves", "class",
                        namedClade( 0.03, "Galliformes", "order",
                                animalTip( "Red junglefowl", "Gallus gallus" ) ) ) );
        final PhylogenyNode tetrapoda = clade( 0.02, amniota,
                namedClade( 0.05, "Amphibia", "class",
                        namedClade( 0.04, "Anura", "order",
                                animalTip( "Western clawed frog", "Xenopus tropicalis" ) ) ) );
        final PhylogenyNode vertebrata = clade( 0.02, tetrapoda,
                namedClade( 0.05, "Actinopterygii", "class",
                        namedClade( 0.04, "Cypriniformes", "order",
                                animalTip( "Zebrafish", "Danio rerio" ) ) ) );
        final PhylogenyNode chordata = namedClade( 0.04, "Chordata", "phylum", vertebrata,
                namedClade( 0.07, "Ascidiacea", "class",
                        namedClade( 0.05, "Phlebobranchia", "order",
                                animalTip( "Sea squirt", "Ciona intestinalis" ) ) ) );
        final PhylogenyNode deuterostomia = clade( 0.04, echinodermata, chordata );

        final PhylogenyNode bilateria = clade( 0.04, protostomia, deuterostomia );
        final PhylogenyNode parahoxozoa = clade( 0.03, cnidaria, bilateria );
        final PhylogenyNode rest_of_animals = clade( 0.03, porifera, parahoxozoa );
        final PhylogenyNode root = namedClade( 0, "Metazoa", "kingdom", ctenophora, rest_of_animals );
        return tree( root, "Animal tree of life (sponges to mammals, demo)",
                     "A 25-species backbone of the animals (Metazoa), from sponges and comb jellies out to the mammals. "
                             + "Built for NESTED clade annotation: every internal clade is annotated at PHYLUM, CLASS or "
                             + "ORDER, so Tools > Annotate Clades by Rank can draw all three at once as nested bars or "
                             + "brackets -- pick 'order' plus 'class' plus 'phylum' and each phylum's classes take shades "
                             + "of that phylum's colour. Also works for a single rank, and for Colorize Subtrees via "
                             + "Taxonomic Rank. Everything resolves OFFLINE; no database lookup is needed. "
                             + "CAVEAT on the deepest node: this tree places Ctenophora (comb jellies) as sister to all "
                             + "other animals, following the chromosome-synteny evidence of Schultz et al. 2023 (Nature "
                             + "618:110-117), but the competing Porifera-sister (sponges-first) hypothesis remains well "
                             + "supported and the animal root is not settled -- read that split as unresolved. Branch "
                             + "lengths are illustrative, not estimated." );
    }

    /** A tip of the animal tree: common name shown, scientific name + species rank for the taxonomy machinery. */
    private static PhylogenyNode animalTip( final String common_name, final String scientific_name )
            throws PhyloXmlDataFormatException {
        final PhylogenyNode n = leaf( common_name );
        final Taxonomy t = new Taxonomy();
        t.setScientificName( scientific_name );
        t.setCommonName( common_name );
        t.setRank( "species" );
        n.getNodeData().setTaxonomy( t );
        return n;
    }

    // ----- "Not re-rootable": a small gene-family phylogram whose file marks it rerootable="false" (as a reconciled
    //       gene tree is, whose root is part of the result). Tools > MAD-Root, Midpoint-Root, GSDIR and the
    //       "Root/Reroot" click option are greyed out, with the reason as their tooltip.
    private static Phylogeny notRerootableTree() {
        final PhylogenyNode root = clade( 0,
                conf( clade( 0.10, blLeaf( "GENE_A_HUMAN", 0.05 ), blLeaf( "GENE_A_MOUSE", 0.07 ) ), 95 ),
                conf( clade( 0.12, blLeaf( "GENE_B_HUMAN", 0.06 ), blLeaf( "GENE_B_MOUSE", 0.08 ) ), 88 ),
                clade( 0.25, blLeaf( "GENE_C_FLY", 0.20 ), blLeaf( "GENE_C_WORM", 0.22 ) ) );
        final Phylogeny phy = tree( root, "Not re-rootable (demo)",
                "Synthetic 6-tip gene-family phylogram marked rerootable=\"false\" in its phyloXML file. Tools > "
                        + "MAD-Root and Midpoint-Root, Analysis > GSDIR, and the \"Root/Reroot\" click option are greyed "
                        + "out, and their tooltip says why." );
        phy.setRerootable( false );
        phy.setDistanceUnit( "substitutions/site" );
        return phy;
    }

    // ----- "Events on branches": a small virus phylogram whose branches state mutations (aptx:branch_event,
    //       applies_to="parent_branch"), each written from the root outward. A new root would turn some of them
    //       around, so the tree is not re-rooted: the re-rooting tools are greyed out with the reason. Its twin
    //       states the SAME texts as plain node properties (my:note) and may be re-rooted.
    private static Phylogeny branchEventsTree( final boolean on_branches ) {
        final PhylogenyNode alpha = clade( 0.004, blLeaf( "isolate_A1", 0.001 ), blLeaf( "isolate_A2", 0.002 ) );
        final PhylogenyNode beta = clade( 0.003, blLeaf( "isolate_B1", 0.002 ), blLeaf( "isolate_B2", 0.001 ) );
        final PhylogenyNode b3 = blLeaf( "isolate_B3", 0.004 );
        final PhylogenyNode beta_all = clade( 0.002, beta, b3 );
        final PhylogenyNode root = clade( 0, alpha, beta_all, blLeaf( "isolate_C1", 0.006 ) );
        branchText( alpha, "S:N501Y", on_branches );
        branchText( alpha, "nuc:A23063T", on_branches );
        branchText( beta_all, "S:D614G", on_branches );
        branchText( beta, "ORF1a:T265I", on_branches );
        branchText( b3, "S:del69-70", on_branches );
        branchText( b3, "nuc:C241T", on_branches );
        final Phylogeny phy = on_branches
                ? tree( root, "Events on branches (demo)",
                        "Synthetic 6-tip virus phylogram whose branches state mutations (aptx:branch_event properties "
                                + "that apply to the parent branch), each written from the root outward. A new root would "
                                + "turn some of them around, so Tools > MAD-Root and Midpoint-Root, Analysis > GSDIR and the "
                                + "node menu's Root/Reroot are greyed out, and their tooltip says why. Compare "
                                + "branch-events-none.xml." )
                : tree( root, "The same texts as node data (demo)",
                        "The twin of branch-events.xml: the same 6-tip phylogram with the same texts as plain node "
                                + "properties (my:note) instead of events on branches. Nothing here depends on where the "
                                + "root is, so the tree may be re-rooted." );
        phy.setDistanceUnit( "substitutions/site" );
        return phy;
    }

    private static void branchText( final PhylogenyNode n, final String text, final boolean on_branch ) {
        PropertiesList pl = n.getNodeData().getProperties();
        if ( pl == null ) {
            pl = new PropertiesList();
            n.getNodeData().setProperties( pl );
        }
        pl.addProperty( on_branch ? new Property( "aptx:branch_event", text, "", "xsd:string", AppliesTo.PARENT_BRANCH )
                : new Property( "my:note", text, "", "xsd:string", AppliesTo.NODE ) );
    }

    // ----- "Unrooted tree with node data": a mammal phylogram DECLARED unrooted (rooted="false") whose internal nodes
    //       carry their order's taxonomy. In the Unrooted layout, hovering an internal node lists the tips on each of
    //       its sides instead of a depth or tips-below, and root-dependent search fields and Tree Properties values are
    //       left out. Re-rooting it (Tools > Midpoint-Root) first warns that the clade of some annotated nodes changes.
    private static Phylogeny unrootedNodeDataTree() throws PhyloXmlDataFormatException {
        // the long Macaque branch puts the midpoint root inside Primates, so re-rooting changes the clade of Primates
        // and Euarchontoglires -- the warning has something to say
        final PhylogenyNode primates = conf( clade( 0.08, blLeaf( "Human", 0.06 ), blLeaf( "Chimpanzee", 0.05 ),
                                                    blLeaf( "Macaque", 0.60 ) ), 98 );
        taxon( primates, "Primates", "order" );
        final PhylogenyNode rodents = conf( clade( 0.12, blLeaf( "Mouse", 0.10 ), blLeaf( "Rat", 0.09 ) ), 100 );
        taxon( rodents, "Rodentia", "order" );
        final PhylogenyNode carnivores = conf( clade( 0.09, blLeaf( "Dog", 0.07 ), blLeaf( "Cat", 0.08 ) ), 97 );
        taxon( carnivores, "Carnivora", "order" );
        final PhylogenyNode euarchontoglires = conf( clade( 0.04, primates, rodents ), 90 );
        taxon( euarchontoglires, "Euarchontoglires", "superorder" );
        final PhylogenyNode root = clade( 0, euarchontoglires, carnivores, blLeaf( "Opossum", 0.20 ) );
        final Phylogeny phy = tree( root, "Unrooted tree with node data (demo)",
                "Synthetic 8-tip mammal phylogram declared UNROOTED, whose internal nodes carry the taxonomy of their "
                        + "order. Show it in the Unrooted layout and hover an internal node: it lists the tips on each of "
                        + "its sides (\"Tips around\") rather than a depth or tips below, and the root-dependent search "
                        + "fields and Tree Properties values are left out. Tools > Midpoint-Root first warns that "
                        + "re-rooting changes the clade of some of the annotated nodes." );
        phy.setRooted( false );
        phy.setDistanceUnit( "substitutions/site" );
        return phy;
    }

    private static Phylogeny tree( final PhylogenyNode root, final String name, final String description ) {
        final Phylogeny phy = new Phylogeny();
        phy.setRoot( root );
        phy.setName( name );
        phy.setDescription( description );
        phy.setRooted( true );
        phy.externalNodesHaveChanged();
        return phy;
    }

    private DemoTreeGenerator() {
    }
}
