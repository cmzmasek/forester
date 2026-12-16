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
import java.awt.GraphicsEnvironment;
import java.awt.image.BufferedImage;
import java.io.File;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.Set;
import java.util.TreeSet;

import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;

/**
 * A subtree view shows that subtree's annotations and clades only (Christian, 2026-12-15: "when we are in a subtree,
 * only annotations and clades for that subtree should be shown"). Views are entered as the user enters them: the node
 * menu's Subtree entry, and the same entry on the view's root to climb back.
 * <ul>
 * <li>RANK LEGEND of Colorize Subtrees ({@code TreePanel.colorizeLegendForView}): a view keeps only the taxa its tips
 * are placed at, counted over the view (a tip placed by its clade's taxon too, also by an ancestor ABOVE the view's
 * root, as its branch was coloured), in the colours dealt on the whole tree;
 * the view's other tips are its "no value" row; a view none of whose tips is placed draws NO rank legend; where the
 * clade bars draw a key of their own it takes the slot (a colour picked on it is stored under the bars' rank); back on
 * the whole tree, the legend as dealt.</li>
 * <li>Deliberately NOT changed (what a legend shows with clades collapsed is not decided): the whole tree's legend with
 * a clade collapsed, and a view's tips inside a collapsed clade, which still count.</li>
 * <li>COLUMNS ({@code TreePanel.columnSpecsForView}): a view draws only the columns its tips carry -- a colour strip, a
 * text column and a stacked bar none of whose series it carries are gone; a symbol column whose one value is falsy (an
 * outline) stays; a pie stays WHOLE while any series has a value there; the matrix is clustered over the view's tips,
 * with its own dendrogram and scale, "Same as Table" is the WHOLE tree's table order, and a Manual order stays as the
 * user left it; a view that carries no column draws
 * none; the user's selection never changes; a column shown with its legend keeps it where the view draws it.</li>
 * <li>A column DRAGGED in a view goes back into the selection: the columns the view hides keep their places; a drag
 * that leaves the matrix order alone keeps the whole tree's clustering (its dendrogram is still drawn); a drag that
 * changes it makes the tab Manual with the order as moved.</li>
 * </ul>
 */
public final class SubtreeViewLegendsTest {

    // (first: the fixtures below are built from it)
    private static final String[] NUMERIC = { "lab:alphaOne", "lab:alphaTwo", "lab:shared", "lab:betaOne", "lab:betaTwo",
            "lab:sb1", "lab:sb2", "lab:pa", "lab:pb" };

    /** X: four tips at Alpha (a2 by X's own genus); Y: three at Beta and W's two, which have no genus but the family
     *  Fam; Z: one more Beta and three tips with nothing -- Beta spans two views, so a view's count is not the whole
     *  tree's. */
    static final String RANK_TREE = "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
            + "<phyloxml xmlns=\"http://www.phyloxml.org\"><phylogeny rooted=\"true\"><clade><name>root</name>\n"
            + "<clade><name>X</name><branch_length>1</branch_length>" + prop( "ncbi:genus", "Alpha", false )
            + tip( "a1", "ncbi:genus", "Alpha" ) + tip( "a2" ) + tip( "a3", "ncbi:genus", "Alpha" )
            + tip( "a4", "ncbi:genus", "Alpha" ) + "</clade>\n"
            + "<clade><name>Y</name><branch_length>1</branch_length>" + tip( "b1", "ncbi:genus", "Beta" )
            + tip( "b2", "ncbi:genus", "Beta" ) + tip( "b3", "ncbi:genus", "Beta" )
            + "<clade><name>W</name><branch_length>1</branch_length>" + tip( "w1", "ncbi:family", "Fam" )
            + tip( "w2", "ncbi:family", "Fam" ) + "</clade></clade>\n"
            + "<clade><name>Z</name><branch_length>1</branch_length>" + tip( "c1" ) + tip( "c2" ) + tip( "c3" )
            + tip( "b4", "ncbi:genus", "Beta" ) + "</clade>\n"
            + "</clade></phylogeny></phyloxml>\n";

    /** P names the genus Pgen and its tips below Q name none: q1, q2 and r1 are placed by P, from ABOVE the views of Q
     *  and of R (inside Q); r2 and r3 are Other, s1 and s2 Sgen. */
    static final String ANCESTOR_TREE = "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
            + "<phyloxml xmlns=\"http://www.phyloxml.org\"><phylogeny rooted=\"true\"><clade><name>root</name>\n"
            + "<clade><name>P</name><branch_length>1</branch_length>" + prop( "ncbi:genus", "Pgen", false )
            + "<clade><name>Q</name><branch_length>1</branch_length>" + tip( "q1" ) + tip( "q2" )
            + "<clade><name>R</name><branch_length>1</branch_length>" + tip( "r1" ) + tip( "r2", "ncbi:genus", "Other" )
            + tip( "r3", "ncbi:genus", "Other" ) + "</clade></clade>\n"
            + tip( "p3", "ncbi:genus", "Pgen" ) + "</clade>\n"
            + "<clade><name>S</name><branch_length>1</branch_length>" + tip( "s1", "ncbi:genus", "Sgen" )
            + tip( "s2", "ncbi:genus", "Sgen" ) + "</clade>\n"
            + "</clade></phylogeny></phyloxml>\n";

    /** A: alphaOne/alphaTwo/shared (the matrix), a falsy flag on a3 alone (inside A2), the pie series pa; B: betaOne/betaTwo/shared, a
     *  host strip, the stacked-bar series sb1/sb2, the pie series pb, a note; C: nothing. The matrix values were
     *  searched for (with MatrixColumnOrder itself) so that A's own clustering differs from the whole tree's order
     *  restricted to it: whole Alpha One, Alpha Two, Beta Two, Shared, Beta One; A alone Shared, Alpha One, Alpha Two.
     *  B alone, from the whole tree's source order as a view orders it: Beta Two, Shared, Beta One (the same as the
     *  whole order restricted; from B's OWN source order it would be Beta Two, Beta One, Shared). */
    static final String COLUMN_TREE = "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
            + "<phyloxml xmlns=\"http://www.phyloxml.org\"><phylogeny rooted=\"true\"><clade><name>root</name>\n"
            + "<clade><name>A</name><branch_length>1</branch_length>"
            + tip( "a1", "lab:alphaOne", "1", "lab:alphaTwo", "8", "lab:shared", "1", "lab:pa", "5" )
            + "<clade><name>A2</name><branch_length>1</branch_length>"
            + tip( "a2", "lab:alphaOne", "9", "lab:alphaTwo", "7", "lab:shared", "4", "lab:pa", "3" )
            + tip( "a3", "lab:alphaOne", "7", "lab:alphaTwo", "8", "lab:shared", "1", "lab:flag", "0" )
            + "</clade></clade>\n"
            + "<clade><name>B</name><branch_length>1</branch_length>"
            + tip( "b1", "lab:betaOne", "19", "lab:betaTwo", "24", "lab:shared", "11", "lab:host", "h1", "lab:sb1", "1",
                   "lab:sb2", "2", "lab:pb", "4", "lab:note", "n1" )
            + tip( "b2", "lab:betaOne", "24", "lab:betaTwo", "20", "lab:shared", "21", "lab:host", "h2", "lab:sb1", "2",
                   "lab:sb2", "1", "lab:pb", "2", "lab:note", "n2" )
            + tip( "b3", "lab:betaOne", "13", "lab:betaTwo", "31", "lab:shared", "12", "lab:host", "h1", "lab:sb1", "3",
                   "lab:sb2", "3", "lab:pb", "1", "lab:note", "n3" )
            + "</clade>\n"
            + "<clade><name>C</name><branch_length>1</branch_length>" + tip( "c1" ) + tip( "c2" ) + "</clade>\n"
            + "</clade></phylogeny></phyloxml>\n";

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "SubtreeViewLegends: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        final boolean[] ok = { true };
        final boolean was = MainFrame.isRenderingOnly();
        try {
            withTree( RANK_TREE, ok, ( mf, tp ) -> rankLegendOfColorize( ok, tp ) );
            withTree( RANK_TREE, ok, ( mf, tp ) -> barsKeyTakesTheSlot( ok, tp ) );
            withTree( ANCESTOR_TREE, ok, ( mf, tp ) -> placedFromAboveTheView( ok, tp ) );
            withTree( COLUMN_TREE, ok, ( mf, tp ) -> columns( ok, tp ) );
            withTree( COLUMN_TREE, ok, ( mf, tp ) -> dragInAView( ok, tp, false ) );
            withTree( COLUMN_TREE, ok, ( mf, tp ) -> dragInAView( ok, tp, true ) );
            withTree( COLUMN_TREE, ok, ( mf, tp ) -> tableOrderInAView( ok, tp ) );
        }
        catch ( final Exception e ) {
            e.printStackTrace();
            fail( ok, "exception: " + e );
        }
        finally {
            MainFrame.setRenderingOnly( was );
        }
        return ok[ 0 ];
    }

    // ---- the rank legend ------------------------------------------------------------------------------------------

    private static void rankLegendOfColorize( final boolean[] ok, final TreePanel tp ) {
        if ( tp.colorByRank( "genus", TaxonSource.TREE ) < 2 ) {
            fail( ok, "precondition: Colorize Subtrees by genus colours the Alpha and Beta clades" );
            return;
        }
        rankLegend( ok, "whole tree", tp, "genus", new String[] { "Alpha", "Beta" }, new int[] { 4, 4 }, 5 );
        final Color alpha = tp.rankLegendColor( "Alpha" );
        final Color beta = tp.rankLegendColor( "Beta" );
        if ( ( alpha == null ) || ( beta == null ) || alpha.equals( beta ) ) {
            fail( ok, "precondition: Alpha and Beta dealt two colours (" + alpha + ", " + beta + ")" );
        }
        // X: a2 has no genus of its own and is placed by X's (the view's root carries it)
        enter( ok, tp, "X" );
        rankLegend( ok, "view of X", tp, "genus", new String[] { "Alpha" }, new int[] { 4 }, 0 );
        sameColour( ok, "view of X", tp, "Alpha", alpha );
        back( ok, tp );
        rankLegend( ok, "back from X", tp, "genus", new String[] { "Alpha", "Beta" }, new int[] { 4, 4 }, 5 );
        // Y: Beta and W's two unplaced tips
        enter( ok, tp, "Y" );
        rankLegend( ok, "view of Y", tp, "genus", new String[] { "Beta" }, new int[] { 3 }, 2 );
        sameColour( ok, "view of Y", tp, "Beta", beta );
        // W collapsed inside the view: a collapsed clade's tips still count (collapse is not decided)
        tp.runNodeMenuEntry( NodeMenuEntry.COLLAPSE_UNCOLLAPSE, named( tp.getPhylogeny(), "W" ) );
        if ( !named( tp.getPhylogeny(), "W" ).isCollapse() ) {
            fail( ok, "precondition: W collapsed in the view of Y" );
        }
        rankLegend( ok, "view of Y, W collapsed", tp, "genus", new String[] { "Beta" }, new int[] { 3 }, 2 );
        tp.runNodeMenuEntry( NodeMenuEntry.COLLAPSE_UNCOLLAPSE, named( tp.getPhylogeny(), "W" ) );
        // W inside Y: no tip placed -- no rank legend at all
        enter( ok, tp, "W" );
        noRankLegend( ok, "view of W (inside Y)", tp );
        back( ok, tp );
        rankLegend( ok, "back from W to Y", tp, "genus", new String[] { "Beta" }, new int[] { 3 }, 2 );
        back( ok, tp );
        // Z: one Beta of the four, three tips with nothing
        enter( ok, tp, "Z" );
        rankLegend( ok, "view of Z", tp, "genus", new String[] { "Beta" }, new int[] { 1 }, 3 );
        sameColour( ok, "view of Z", tp, "Beta", beta );
        back( ok, tp );
        rankLegend( ok, "back from Z", tp, "genus", new String[] { "Alpha", "Beta" }, new int[] { 4, 4 }, 5 );
        sameColour( ok, "back from Z", tp, "Alpha", alpha );
        sameColour( ok, "back from Z", tp, "Beta", beta );
        // a collapse on the whole tree is not a view: the legend as dealt
        tp.runNodeMenuEntry( NodeMenuEntry.COLLAPSE_UNCOLLAPSE, named( tp.getPhylogeny(), "X" ) );
        if ( !named( tp.getPhylogeny(), "X" ).isCollapse() ) {
            fail( ok, "precondition: X collapsed" );
        }
        rankLegend( ok, "whole tree, X collapsed", tp, "genus", new String[] { "Alpha", "Beta" }, new int[] { 4, 4 }, 5 );
    }

    /** A tip placed by an ancestor ABOVE the view's root counts at that ancestor's taxon, as its branch is coloured
     *  (code review, 2026-12-15): the view's root is a parentless copy, so the walk up has to go on past it -- also
     *  past the root of the view in between (R inside Q). */
    private static void placedFromAboveTheView( final boolean[] ok, final TreePanel tp ) {
        if ( tp.colorByRank( "genus", TaxonSource.TREE ) < 2 ) {
            fail( ok, "precondition: Colorize Subtrees by genus colours Pgen, Other and Sgen" );
            return;
        }
        rankLegend( ok, "whole tree", tp, "genus", new String[] { "Other", "Pgen", "Sgen" }, new int[] { 2, 4, 2 }, 0 );
        final Color pgen = tp.rankLegendColor( "Pgen" );
        enter( ok, tp, "P" ); // the control: P is the view's root, whose copy carries its genus
        rankLegend( ok, "view of P", tp, "genus", new String[] { "Other", "Pgen" }, new int[] { 2, 4 }, 0 );
        back( ok, tp );
        enter( ok, tp, "Q" );
        rankLegend( ok, "view of Q (inside P)", tp, "genus", new String[] { "Other", "Pgen" }, new int[] { 2, 3 }, 0 );
        if ( pgen != null ) {
            sameColour( ok, "view of Q (inside P)", tp, "Pgen", pgen );
        }
        enter( ok, tp, "R" );
        rankLegend( ok, "view of R (inside the view of Q)", tp, "genus", new String[] { "Other", "Pgen" },
                    new int[] { 2, 1 }, 0 );
        back( ok, tp );
        rankLegend( ok, "back from R to Q", tp, "genus", new String[] { "Other", "Pgen" }, new int[] { 2, 3 }, 0 );
        back( ok, tp );
        back( ok, tp );
        rankLegend( ok, "back on the whole tree", tp, "genus", new String[] { "Other", "Pgen", "Sgen" },
                    new int[] { 2, 4, 2 }, 0 );
    }

    /** Family bars first, Colorize Subtrees by genus last (it owns the slot): where no genus is placed, the bars' key. */
    private static void barsKeyTakesTheSlot( final boolean[] ok, final TreePanel tp ) {
        final int bands = tp.setCladeLevels( Collections.singletonList( new CladeLevel.Spec( "family",
                TreePanel.CLADE_LABEL_ANGLE.VERTICAL ) ), TreePanel.CLADE_VIS.BARS, true, TaxonSource.TREE );
        if ( bands < 1 ) {
            fail( ok, "precondition: family bars placed" );
            return;
        }
        tp.setEdited( true );
        if ( tp.colorByRank( "genus", TaxonSource.TREE ) < 2 ) {
            fail( ok, "precondition: Colorize Subtrees by genus" );
            return;
        }
        rankLegend( ok, "bars + colorize, whole tree", tp, "genus", new String[] { "Alpha", "Beta" }, new int[] { 4, 4 },
                    5 );
        enter( ok, tp, "W" );
        rankLegend( ok, "bars + colorize, view of W", tp, "family", new String[] { "Fam" }, new int[] { 2 }, 0 );
        if ( !"family".equals( tp.rankLegendRankForTest( "Fam" ) ) ) {
            fail( ok, "view of W: a colour picked on the Fam row is stored under family, got "
                    + tp.rankLegendRankForTest( "Fam" ) );
        }
        back( ok, tp ); // to Y: Colorize Subtrees has rows there and owns the slot again
        rankLegend( ok, "bars + colorize, view of Y", tp, "genus", new String[] { "Beta" }, new int[] { 3 }, 2 );
        back( ok, tp );
        enter( ok, tp, "X" );
        rankLegend( ok, "bars + colorize, view of X", tp, "genus", new String[] { "Alpha" }, new int[] { 4 }, 0 );
        back( ok, tp );
        rankLegend( ok, "bars + colorize, back", tp, "genus", new String[] { "Alpha", "Beta" }, new int[] { 4, 4 }, 5 );
    }

    private static void rankLegend( final boolean[] ok, final String what, final TreePanel tp, final String rank,
                                    final String[] taxa, final int[] counts, final int missing ) {
        paint( tp );
        final Set<String> rows = new TreeSet<>( tp.rankLegendColorsForTest().keySet() );
        if ( !rows.equals( new TreeSet<>( Arrays.asList( taxa ) ) ) ) {
            fail( ok, what + ": the rank legend's rows should be " + Arrays.toString( taxa ) + ", got " + rows );
        }
        for( int i = 0; i < taxa.length; ++i ) {
            final Integer n = tp.rankLegendCount( taxa[ i ] );
            if ( ( n == null ) || ( n != counts[ i ] ) ) {
                fail( ok, what + ": " + taxa[ i ] + " should count " + counts[ i ] + " tips, got " + n );
            }
        }
        if ( tp.rankLegendMissingForTest() != missing ) {
            fail( ok, what + ": the \"no value\" row should count " + missing + ", got " + tp.rankLegendMissingForTest() );
        }
        if ( !( "Taxonomy: " + rank ).equals( tp.rankLegendTitleForTest() ) ) {
            fail( ok, what + ": the legend is the " + rank + " legend, got " + tp.rankLegendTitleForTest() );
        }
        if ( tp.getRankLegendBoundsForTest() == null ) {
            fail( ok, what + ": the rank legend is drawn" );
        }
    }

    private static void noRankLegend( final boolean[] ok, final String what, final TreePanel tp ) {
        paint( tp );
        if ( tp.hasRankLegend() || ( tp.getRankLegendBoundsForTest() != null ) ) {
            fail( ok, what + ": no tip placed -- no rank legend, got rows " + tp.rankLegendColorsForTest() + " drawn at "
                    + tp.getRankLegendBoundsForTest() );
        }
    }

    private static void sameColour( final boolean[] ok, final String what, final TreePanel tp, final String taxon,
                                    final Color dealt ) {
        if ( !dealt.equals( tp.rankLegendColor( taxon ) ) ) {
            fail( ok, what + ": " + taxon + " keeps the colour dealt on the whole tree " + dealt + ", got "
                    + tp.rankLegendColor( taxon ) );
        }
    }

    // ---- the columns ----------------------------------------------------------------------------------------------

    /** The selection, in the Annotation Columns dialog's row order. */
    private static List<AnnotationColumns.ColumnSpec> selection() {
        final List<AnnotationColumns.ColumnSpec> s = new ArrayList<>();
        s.add( new AnnotationColumns.ColumnSpec( "lab:host", AnnotationColumns.Type.COLOR_STRIP ) );
        for( final String ref : new String[] { "lab:alphaOne", "lab:alphaTwo", "lab:shared", "lab:betaOne",
                "lab:betaTwo" } ) {
            s.add( new AnnotationColumns.ColumnSpec( ref, AnnotationColumns.Type.MATRIX ) );
        }
        s.add( new AnnotationColumns.ColumnSpec( "lab:flag", AnnotationColumns.Type.SYMBOL ) );
        s.add( new AnnotationColumns.ColumnSpec( "lab:sb1", AnnotationColumns.Type.STACKED_BAR ) );
        s.add( new AnnotationColumns.ColumnSpec( "lab:sb2", AnnotationColumns.Type.STACKED_BAR ) );
        s.add( new AnnotationColumns.ColumnSpec( "lab:pa", AnnotationColumns.Type.PIE ) );
        s.add( new AnnotationColumns.ColumnSpec( "lab:pb", AnnotationColumns.Type.PIE ) );
        s.add( new AnnotationColumns.ColumnSpec( "lab:note", AnnotationColumns.Type.TEXT ) );
        return s;
    }

    /** As the Annotation Columns dialog's OK applies them ({@code MainFrame}: the tab's order mode first). */
    private static void applySelection( final TreePanel tp ) {
        tp.setAnnotationColumns( MatrixColumnOrder.apply( selection(), tp.getMatrixColumnOrder(), tp.getPhylogeny() ) );
    }

    private static void columns( final boolean[] ok, final TreePanel tp ) {
        applySelection( tp );
        if ( tp.getMatrixColumnOrder() != MatrixColumnOrder.Mode.CLUSTERED ) {
            fail( ok, "precondition: the tab clusters the matrix, got " + tp.getMatrixColumnOrder() );
        }
        final List<AnnotationColumns.ColumnSpec> chosen = new ArrayList<>( tp.getAnnotationColumnSpecs() );
        final List<String> whole = drawn( tp );
        if ( whole.size() != 10 ) {
            fail( ok, "precondition: the whole tree draws ten columns (the stacked bar and the pie one each), got "
                    + whole );
        }
        if ( tp.matrixColumnDendrogram() == null ) {
            fail( ok, "precondition: the whole tree's matrix is clustered and its dendrogram drawn" );
        }
        // a column shown with its legend: Shared, then Beta One
        final int shared_whole = whole.indexOf( "MATRIX lab:shared" );
        tp.setFocusedAnnotationColumn( shared_whole );
        if ( tp.focusedAnnotationColumnForTest() != shared_whole ) {
            fail( ok, "precondition: the Shared column's legend shown (" + tp.focusedAnnotationColumnForTest() + ")" );
        }
        // A: the matrix clustered over A's tips, the falsy flag kept, the pie whole; no strip, stacked bar, note
        enter( ok, tp, "A" );
        columnsAre( ok, "view of A", tp, "MATRIX lab:shared", "MATRIX lab:alphaOne", "MATRIX lab:alphaTwo",
                    "SYMBOL lab:flag", "PIE lab:pa" );
        matrixOfTheView( ok, "view of A", tp, 3, "1", "9" );
        if ( tp.focusedAnnotationColumnForTest() != 0 ) {
            fail( ok, "view of A: the Shared column keeps its legend at its place in the view (0), got "
                    + tp.focusedAnnotationColumnForTest() );
        }
        sameSelection( ok, "view of A", tp, chosen );
        // A2 collapsed inside the view: its tips still count (collapse is not decided) -- the flag is a3's alone
        tp.runNodeMenuEntry( NodeMenuEntry.COLLAPSE_UNCOLLAPSE, named( tp.getPhylogeny(), "A2" ) );
        if ( !named( tp.getPhylogeny(), "A2" ).isCollapse() ) {
            fail( ok, "precondition: A2 collapsed in the view of A" );
        }
        columnsAre( ok, "view of A, A2 collapsed", tp, "MATRIX lab:shared", "MATRIX lab:alphaOne", "MATRIX lab:alphaTwo",
                    "SYMBOL lab:flag", "PIE lab:pa" );
        tp.runNodeMenuEntry( NodeMenuEntry.COLLAPSE_UNCOLLAPSE, named( tp.getPhylogeny(), "A2" ) );
        back( ok, tp );
        columnsAre( ok, "back from A", tp, whole.toArray( new String[ 0 ] ) );
        if ( tp.focusedAnnotationColumnForTest() != shared_whole ) {
            fail( ok, "back from A: the Shared column keeps its legend (" + shared_whole + "), got "
                    + tp.focusedAnnotationColumnForTest() );
        }
        // B: the matrix clustered over B's tips; the strip, the stacked bar, the pie (whole) and the note; no flag
        tp.setFocusedAnnotationColumn( whole.indexOf( "MATRIX lab:betaOne" ) );
        enter( ok, tp, "B" );
        // (Beta One and Shared are B's closest pair -- sqrt 74 against sqrt 365 and sqrt 531 -- clustered from the
        // whole tree's source order, which meets Shared first)
        columnsAre( ok, "view of B", tp, "COLOR_STRIP lab:host", "MATRIX lab:betaTwo", "MATRIX lab:shared",
                    "MATRIX lab:betaOne", "STACKED_BAR lab:sb1", "PIE lab:pa", "TEXT lab:note" );
        matrixOfTheView( ok, "view of B", tp, 3, "11", "31" );
        if ( tp.focusedAnnotationColumnForTest() != 3 ) {
            fail( ok, "view of B: the Beta One column keeps its legend (3), got " + tp.focusedAnnotationColumnForTest() );
        }
        back( ok, tp );
        // Beta One focused, then A, which does not draw it: no legend
        tp.setFocusedAnnotationColumn( whole.indexOf( "MATRIX lab:betaOne" ) );
        enter( ok, tp, "A" );
        if ( tp.focusedAnnotationColumnForTest() != -1 ) {
            fail( ok, "view of A: the Beta One column is not drawn there, nor its legend; got focused column "
                    + tp.focusedAnnotationColumnForTest() );
        }
        back( ok, tp );
        // C carries nothing: no column at all
        enter( ok, tp, "C" );
        if ( tp.hasAnnotationColumns() ) {
            fail( ok, "view of C: no tip carries a column -- none drawn, got " + drawn( tp ) );
        }
        sameSelection( ok, "view of C", tp, chosen );
        back( ok, tp );
        columnsAre( ok, "back from C", tp, whole.toArray( new String[ 0 ] ) );
        // a collapse is not a view: every column stays
        tp.runNodeMenuEntry( NodeMenuEntry.COLLAPSE_UNCOLLAPSE, named( tp.getPhylogeny(), "B" ) );
        if ( !named( tp.getPhylogeny(), "B" ).isCollapse() ) {
            fail( ok, "precondition: B collapsed" );
        }
        columnsAre( ok, "whole tree, B collapsed", tp, whole.toArray( new String[ 0 ] ) );
        tp.runNodeMenuEntry( NodeMenuEntry.COLLAPSE_UNCOLLAPSE, named( tp.getPhylogeny(), "B" ) );
        // MANUAL (a drag on the whole tree put Alpha Two first): a view keeps the user's order, not A's clustering
        final int first_matrix = firstMatrix( whole );
        final int two_at = whole.indexOf( "MATRIX lab:alphaTwo" );
        if ( two_at == first_matrix ) {
            fail( ok, "fixture: Alpha Two must not be the whole tree's first matrix column for the Manual case" );
        }
        tp.moveAnnotationColumn( two_at, first_matrix );
        if ( tp.getMatrixColumnOrder() != MatrixColumnOrder.Mode.MANUAL ) {
            fail( ok, "precondition: moving Alpha Two first made the tab Manual, got " + tp.getMatrixColumnOrder() );
        }
        final List<String> manual = MatrixColumnOrder.matrixRefs( tp.getAnnotationColumnSpecs() );
        final List<String> manual_a = new ArrayList<>();
        for( final String ref : manual ) {
            if ( ref.startsWith( "lab:alpha" ) || ref.equals( "lab:shared" ) ) {
                manual_a.add( ref );
            }
        }
        enter( ok, tp, "A" );
        if ( !Arrays.asList( "lab:alphaTwo", "lab:alphaOne", "lab:shared" ).equals( manual_a )
                || !MatrixColumnOrder.matrixRefs( viewSpecs( tp ) ).equals( manual_a ) ) {
            fail( ok, "view of A, Manual: the user's order, Alpha Two, Alpha One, Shared " + manual_a + ", got "
                    + MatrixColumnOrder.matrixRefs( viewSpecs( tp ) ) );
        }
        if ( tp.matrixColumnDendrogram() != null ) {
            fail( ok, "view of A, Manual: no clustering, no dendrogram" );
        }
        back( ok, tp );
    }

    /** A drag in the view of A: {@code manual} moves a matrix column (the tab goes Manual), else the flag first. */
    private static void dragInAView( final boolean[] ok, final TreePanel tp, final boolean manual ) {
        applySelection( tp );
        final List<AnnotationColumns.ColumnSpec> before = new ArrayList<>( tp.getAnnotationColumnSpecs() );
        final List<String> matrix_before = MatrixColumnOrder.matrixRefs( before );
        enter( ok, tp, "A" );
        columnsAre( ok, "drag: view of A", tp, "MATRIX lab:shared", "MATRIX lab:alphaOne", "MATRIX lab:alphaTwo",
                    "SYMBOL lab:flag", "PIE lab:pa" );
        final String what = manual ? "drag Shared after Alpha One in the view of A"
                : "drag the flag first in the view of A";
        if ( !( manual ? tp.moveAnnotationColumn( 0, 2 ) : tp.moveAnnotationColumn( 3, 0 ) ) ) {
            fail( ok, what + ": precondition: the column moved" );
            return;
        }
        if ( manual ) {
            columnsAre( ok, what, tp, "MATRIX lab:alphaOne", "MATRIX lab:shared", "MATRIX lab:alphaTwo", "SYMBOL lab:flag",
                        "PIE lab:pa" );
            if ( tp.getMatrixColumnOrder() != MatrixColumnOrder.Mode.MANUAL ) {
                fail( ok, what + ": the matrix order changed -- Manual, got " + tp.getMatrixColumnOrder() );
            }
        }
        else {
            columnsAre( ok, what, tp, "SYMBOL lab:flag", "MATRIX lab:shared", "MATRIX lab:alphaOne", "MATRIX lab:alphaTwo",
                        "PIE lab:pa" );
            if ( tp.getMatrixColumnOrder() != MatrixColumnOrder.Mode.CLUSTERED ) {
                fail( ok, what + ": the matrix order is untouched -- still clustered, got " + tp.getMatrixColumnOrder() );
            }
        }
        // the selection: the columns the view hides keep their places -- a hidden MATRIX column its place in the
        // matrix's order where the tab keeps a derived one (the flag went before the whole matrix block)
        final List<AnnotationColumns.ColumnSpec> after = tp.getAnnotationColumnSpecs();
        final List<String> hidden_refs = new ArrayList<>( Arrays.asList( "lab:host", "lab:sb1", "lab:sb2", "lab:pb",
                                                                         "lab:note" ) );
        if ( manual ) {
            hidden_refs.addAll( Arrays.asList( "lab:betaOne", "lab:betaTwo" ) );
        }
        for( final String hidden : hidden_refs ) {
            if ( indexOf( before, hidden ) != indexOf( after, hidden ) ) {
                fail( ok, what + ": " + hidden + ", hidden in the view, keeps its place in the selection ("
                        + indexOf( before, hidden ) + "), got " + indexOf( after, hidden ) );
            }
        }
        final List<String> matrix_after = MatrixColumnOrder.matrixRefs( after );
        if ( manual ) {
            // the view's three in their new order at the places they held, Beta One and Beta Two where they were
            final List<String> in_view = Arrays.asList( "lab:alphaOne", "lab:shared", "lab:alphaTwo" );
            final List<String> expected = new ArrayList<>( matrix_before );
            int k = 0;
            for( int i = 0; i < expected.size(); ++i ) {
                if ( in_view.contains( expected.get( i ) ) ) {
                    expected.set( i, in_view.get( k++ ) ); // the view's new order: Alpha One, Shared, Alpha Two
                }
            }
            if ( !matrix_after.equals( expected ) ) {
                fail( ok, what + ": the selection's matrix order " + expected + ", got " + matrix_after );
            }
        }
        else {
            if ( !matrix_after.equals( matrix_before ) ) {
                fail( ok, what + ": the whole tree's matrix order stays " + matrix_before + ", got " + matrix_after );
            }
            if ( indexOf( after, "lab:flag" ) > Math.min( indexOf( after, "lab:alphaOne" ),
                                                          Math.min( indexOf( after, "lab:alphaTwo" ),
                                                                    indexOf( after, "lab:shared" ) ) ) ) {
                fail( ok, what + ": the flag goes before the matrix in the selection too, got " + specText( after ) );
            }
        }
        back( ok, tp );
        if ( manual ) {
            if ( tp.matrixColumnDendrogram() != null ) {
                fail( ok, what + ", back on the whole tree: Manual, no dendrogram" );
            }
        }
        else if ( tp.matrixColumnDendrogram() == null ) {
            fail( ok, what + ", back on the whole tree: still clustered -- the whole tree's dendrogram is drawn" );
        }
    }

    /** "Same as Table" in a view is the WHOLE tree's table order (code review, 2026-12-15): b1, the first tip of B,
     *  lists Beta One, Beta Two, Shared, so B's own first appearances would put Shared last; the whole tree meets
     *  Shared first (on a1). A drag that leaves the matrix alone leaves the tab in its mode. */
    private static void tableOrderInAView( final boolean[] ok, final TreePanel tp ) {
        tp.setMatrixColumnOrder( MatrixColumnOrder.Mode.TABLE );
        applySelection( tp );
        columnsAre( ok, "Same as Table, whole tree", tp, "COLOR_STRIP lab:host", "MATRIX lab:alphaOne",
                    "MATRIX lab:alphaTwo", "MATRIX lab:shared", "MATRIX lab:betaOne", "MATRIX lab:betaTwo",
                    "SYMBOL lab:flag", "STACKED_BAR lab:sb1", "PIE lab:pa", "TEXT lab:note" );
        final List<String> matrix_whole = MatrixColumnOrder.matrixRefs( tp.getAnnotationColumnSpecs() );
        enter( ok, tp, "B" );
        columnsAre( ok, "Same as Table, view of B", tp, "COLOR_STRIP lab:host", "MATRIX lab:shared", "MATRIX lab:betaOne",
                    "MATRIX lab:betaTwo", "STACKED_BAR lab:sb1", "PIE lab:pa", "TEXT lab:note" );
        if ( !tp.moveAnnotationColumn( 6, 0 ) ) {
            fail( ok, "Same as Table, view of B: precondition: the note column moved" );
            return;
        }
        columnsAre( ok, "Same as Table, view of B, the note moved first", tp, "TEXT lab:note", "COLOR_STRIP lab:host",
                    "MATRIX lab:shared", "MATRIX lab:betaOne", "MATRIX lab:betaTwo", "STACKED_BAR lab:sb1", "PIE lab:pa" );
        if ( tp.getMatrixColumnOrder() != MatrixColumnOrder.Mode.TABLE ) {
            fail( ok, "Same as Table, view of B, the note moved first: the matrix is untouched -- still Same as Table, got "
                    + tp.getMatrixColumnOrder() );
        }
        back( ok, tp );
        if ( !MatrixColumnOrder.matrixRefs( tp.getAnnotationColumnSpecs() ).equals( matrix_whole ) ) {
            fail( ok, "Same as Table, back on the whole tree: the matrix order stays " + matrix_whole + ", got "
                    + MatrixColumnOrder.matrixRefs( tp.getAnnotationColumnSpecs() ) );
        }
    }

    private static void columnsAre( final boolean[] ok, final String what, final TreePanel tp, final String... expected ) {
        paint( tp );
        final List<String> got = drawn( tp );
        if ( !got.equals( Arrays.asList( expected ) ) ) {
            fail( ok, what + ": the columns drawn should be " + Arrays.toString( expected ) + ", got " + got );
        }
    }

    private static void matrixOfTheView( final boolean[] ok, final String what, final TreePanel tp, final int leaves,
                                         final String min, final String max ) {
        final MatrixColumnOrder.Dendrogram d = tp.matrixColumnDendrogram();
        if ( ( d == null ) || ( d.order().length != leaves ) ) {
            fail( ok, what + ": the view's matrix is clustered and its own dendrogram drawn, over " + leaves
                    + " columns; got " + d );
        }
        else {
            for( final double h : d.height() ) {
                if ( Double.isInfinite( h ) ) {
                    fail( ok, what + ": no merge with a column the view does not carry (infinite height): " + d );
                }
            }
        }
        final AnnotationColumns ac = tp.annotationColumnsForTest();
        for( int i = 0; ( ac != null ) && ( i < ac.size() ); ++i ) {
            final AnnotationColumns.Column c = ac.getColumn( i );
            if ( ( c.getType() == AnnotationColumns.Type.MATRIX ) && ( !min.equals( c.getScheme().getGradientMinLabel() )
                    || !max.equals( c.getScheme().getGradientMaxLabel() ) ) ) {
                fail( ok, what + ": the matrix scale is the view's, " + min + " to " + max + ", got "
                        + c.getScheme().getGradientMinLabel() + " to " + c.getScheme().getGradientMaxLabel() );
            }
        }
    }

    private static void sameSelection( final boolean[] ok, final String what, final TreePanel tp,
                                       final List<AnnotationColumns.ColumnSpec> chosen ) {
        final List<AnnotationColumns.ColumnSpec> now = tp.getAnnotationColumnSpecs();
        boolean same = ( now != null ) && ( now.size() == chosen.size() );
        for( int i = 0; same && ( i < chosen.size() ); ++i ) {
            same = now.get( i ) == chosen.get( i );
        }
        if ( !same ) {
            fail( ok, what + ": the user's selection is unchanged " + specText( chosen ) + ", got " + specText( now ) );
        }
    }

    /** The columns drawn, "TYPE ref" each (a merged column by its first series). */
    private static List<String> drawn( final TreePanel tp ) {
        final List<String> out = new ArrayList<>();
        final AnnotationColumns ac = tp.annotationColumnsForTest();
        for( int i = 0; ( ac != null ) && ( i < ac.size() ); ++i ) {
            out.add( ac.getColumn( i ).getType() + " " + ac.getColumn( i ).getRef() );
        }
        return out;
    }

    /** The specs the view draws, read off the drawn columns (MATRIX columns are never merged). */
    private static List<AnnotationColumns.ColumnSpec> viewSpecs( final TreePanel tp ) {
        final List<AnnotationColumns.ColumnSpec> out = new ArrayList<>();
        final AnnotationColumns ac = tp.annotationColumnsForTest();
        for( int i = 0; ( ac != null ) && ( i < ac.size() ); ++i ) {
            out.add( new AnnotationColumns.ColumnSpec( ac.getColumn( i ).getRef(), ac.getColumn( i ).getType() ) );
        }
        return out;
    }

    private static int firstMatrix( final List<String> drawn ) {
        for( int i = 0; i < drawn.size(); ++i ) {
            if ( drawn.get( i ).startsWith( "MATRIX " ) ) {
                return i;
            }
        }
        return -1;
    }

    private static int indexOf( final List<AnnotationColumns.ColumnSpec> specs, final String ref ) {
        for( int i = 0; i < specs.size(); ++i ) {
            if ( specs.get( i )._ref.equals( ref ) ) {
                return i;
            }
        }
        return -1;
    }

    private static String specText( final List<AnnotationColumns.ColumnSpec> specs ) {
        final List<String> out = new ArrayList<>();
        if ( specs != null ) {
            for( final AnnotationColumns.ColumnSpec s : specs ) {
                out.add( s._type + " " + s._ref );
            }
        }
        return out.toString();
    }

    // ---- views, windows, fixtures ---------------------------------------------------------------------------------

    /** Into the subtree of {@code name}, through the node menu. */
    private static void enter( final boolean[] ok, final TreePanel tp, final String name ) {
        tp.runNodeMenuEntry( NodeMenuEntry.SUBTREE, named( tp.getPhylogeny(), name ) );
        if ( !tp.isCurrentTreeIsSubtree() || !name.equals( tp.getPhylogeny().getRoot().getName() ) ) {
            fail( ok, "precondition: the view of " + name + " shown (root " + tp.getPhylogeny().getRoot().getName() + ")" );
        }
    }

    /** One level back, through the node menu on the view's root ("Return to Supertree"): the parent's view, or the
     *  whole tree (root "root"). */
    private static void back( final boolean[] ok, final TreePanel tp ) {
        final String from = tp.getPhylogeny().getRoot().getName();
        final String to = "W".equals( from ) ? "Y" : "R".equals( from ) ? "Q" : "Q".equals( from ) ? "P" : "root";
        tp.runNodeMenuEntry( NodeMenuEntry.SUBTREE, tp.getPhylogeny().getRoot() );
        if ( !to.equals( tp.getPhylogeny().getRoot().getName() ) || ( tp.isCurrentTreeIsSubtree() == "root".equals( to ) ) ) {
            fail( ok, "precondition: back from the view of " + from + " to " + to + ", got root "
                    + tp.getPhylogeny().getRoot().getName() );
        }
    }

    private static PhylogenyNode named( final Phylogeny phy, final String name ) {
        for( final PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( name.equals( n.getName() ) ) {
                return n;
            }
        }
        throw new IllegalArgumentException( "no node " + name );
    }

    private interface Body {

        void run( MainFrame mf, TreePanel tp ) throws Exception;
    }

    private static void withTree( final String xml, final boolean[] ok, final Body body ) throws Exception {
        final File f = File.createTempFile( "subtree-view-legends", ".xml" );
        f.deleteOnExit();
        Files.write( f.toPath(), xml.getBytes( StandardCharsets.UTF_8 ) );
        final Phylogeny phy = FigureRenderer.readTrees( f )[ 0 ];
        SwingUtilities.invokeAndWait( () -> {
            MainFrame mf = null;
            try {
                MainFrame.setRenderingOnly( true ); // no load-time dialogs
                mf = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration() );
                mf._window.setLocation( -32000, -32000 );
                mf._window.setVisible( true );
                final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                tp.setColorByPropertyRef( null ); // the load-time auto-colour: these legends are not under test
                mf.getMainPanel().getControlPanel().showWhole();
                body.run( mf, tp );
            }
            catch ( final Exception e ) {
                e.printStackTrace();
                fail( ok, "exception: " + e );
            }
            finally {
                if ( mf != null ) {
                    mf.dispose();
                }
            }
        } );
    }

    private static void paint( final TreePanel tp ) {
        tp.validate();
        tp.printAll( new BufferedImage( Math.max( 100, tp.getWidth() ), Math.max( 100, tp.getHeight() ),
                                        BufferedImage.TYPE_INT_RGB ).getGraphics() );
    }

    private static String tip( final String name, final String... ref_value ) {
        final StringBuilder sb = new StringBuilder( "<clade><name>" + name + "</name><branch_length>1</branch_length>" );
        for( int i = 0; i < ref_value.length; i += 2 ) {
            sb.append( prop( ref_value[ i ], ref_value[ i + 1 ], Arrays.asList( NUMERIC ).contains( ref_value[ i ] ) ) );
        }
        return sb.append( "</clade>" ).toString();
    }

    private static String prop( final String ref, final String value, final boolean numeric ) {
        return "<property ref=\"" + ref + "\" datatype=\"" + ( numeric ? "xsd:decimal" : "xsd:string" )
                + "\" applies_to=\"node\">" + value + "</property>";
    }

    private static void fail( final boolean[] ok, final String message ) {
        System.out.println( "  [SubtreeViewLegendsTest] " + message );
        ok[ 0 ] = false;
    }
}
