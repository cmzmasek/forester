// Tests for the gene track: its drawing rules, and the track itself in the window, every layout.
//
// FORESTER -- software libraries and applications
// for evolutionary biology research and applications.
//
// Copyright (C) 2026 Christian M. Zmasek
// All rights reserved
//
// This library is free software; you can redistribute it and/or
// modify it under the terms of the GNU Lesser General Public
// License as published by the Free Software Foundation; either
// version 2.1 of the License, or (at your option) any later version.
//
// This library is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
// Lesser General Public License for more details.
//
// You should have received a copy of the GNU Lesser General Public
// License along with this library; if not, write to the Free Software
// Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301, USA

package org.forester.archaeopteryx;

import java.awt.Color;
import java.awt.Component;
import java.awt.Container;
import java.awt.GraphicsEnvironment;
import java.awt.Graphics2D;
import java.awt.Rectangle;
import java.awt.event.MouseEvent;
import java.awt.geom.Path2D;
import java.awt.geom.Rectangle2D;
import java.awt.image.BufferedImage;
import java.io.File;
import java.util.ArrayList;
import java.util.List;

import javax.swing.AbstractButton;
import javax.swing.JComboBox;
import javax.swing.SwingUtilities;

import org.forester.archaeopteryx.GeneRegions.Gene;
import org.forester.archaeopteryx.Options.PHYLOGENY_GRAPHICS_TYPE;
import org.forester.archaeopteryx.Options.TREE_ORIENTATION;
import org.forester.archaeopteryx.TreePanel.GeneHit;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;

/**
 * The gene track (genome regions) as drawn.
 * <ul>
 * <li><b>The rules that need no panel</b> ({@link GeneTrack}): the arrow's shape and direction, where a click goes
 * (the numbers of Archaeopteryx.js's {@code test/gene_test.js}), the ink on an arrow, the hover card's lines.</li>
 * <li><b>The track in the window</b>, on {@code forester/demo/genome-regions.xml} opened as File &gt; Open does, in
 * ALL FIVE layouts: the tree opens with the track; every one of the 116 genes of its eleven regions is drawn, inside
 * the panel; the anchor gene stands at the same place in every row; an arrow under the pointer is found and names
 * itself; colours follow the family; switching the track off draws nothing; "no anchor" breaks the line-up and "auto"
 * restores it; a collapsed clade's rows go; the legend lists the shared families; the settings travel with a figure
 * and Reset puts them back. The twin, {@code genome-regions-none.xml}, is never offered the track.</li>
 * <li><b>The Settings controls and the legend</b>: Settings &gt; Layout &gt; Genome Regions sets the tab's names,
 * anchor, family prefix and width; a tab switch re-seeds the lists from the tab in front and writes nothing onto it
 * (greyed and empty for a tree that is not one of genomes); the gene-family legend is grabbed, dragged, sent home by
 * a double click, and counts in the legend column only where it stands by default.</li>
 * </ul>
 * The windowed half is a no-op on a headless box.
 */
public final class GeneTrackTest {

    private static final String     DEMO    = "forester/demo/genome-regions.xml";
    private static final String     TWIN    = "forester/demo/genome-regions-none.xml";
    private static final Object[][] LAYOUTS = {
            { "root at the left", PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR, TREE_ORIENTATION.ROOT_LEFT },
            { "root at the top", PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR, TREE_ORIENTATION.ROOT_TOP },
            { "root at the bottom", PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR, TREE_ORIENTATION.ROOT_BOTTOM },
            { "circular", PHYLOGENY_GRAPHICS_TYPE.CIRCULAR, TREE_ORIENTATION.ROOT_LEFT },
            { "unrooted", PHYLOGENY_GRAPHICS_TYPE.UNROOTED, TREE_ORIENTATION.ROOT_LEFT } };

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "GeneTrack: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        try {
            boolean ok = arrows();
            ok &= references();
            ok &= inkAndReadout();
            if ( !GraphicsEnvironment.isHeadless() ) {
                ok &= inTheWindow();
                ok &= theTwin();
                ok &= settingsAndLegend();
                ok &= ringBesideDomains();
            }
            return ok;
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
    }

    // ---- the rules that need no panel ---------------------------------------------------------------------------

    private static boolean arrows() {
        boolean ok = true;
        // 40 x 10, pointing right: the head is half the height (5) long, its point on the right at mid height
        final Path2D.Double right = GeneTrack.arrow( 100, 20, 40, 10, 1 );
        final Rectangle2D b = right.getBounds2D();
        ok &= ck( ( b.getX() == 100 ) && ( b.getY() == 20 ) && ( b.getWidth() == 40 ) && ( b.getHeight() == 10 ), "the arrow's box" );
        ok &= ck( right.contains( 101, 21 ) && right.contains( 134, 29 ) && right.contains( 139, 25 ) && !right.contains( 139, 21 )
                && !right.contains( 139, 29 ), "pointing right: a box, then a point on the right" );
        final Path2D.Double left = GeneTrack.arrow( 100, 20, 40, 10, -1 );
        ok &= ck( left.contains( 139, 21 ) && left.contains( 106, 29 ) && left.contains( 101, 25 ) && !left.contains( 101, 21 )
                && !left.contains( 101, 29 ), "pointing left: the point on the left" );
        // shorter than its head: a triangle that still shows its direction
        final Path2D.Double tiny = GeneTrack.arrow( 0, 0, 3, 10, 1 );
        ok &= ck( tiny.contains( 0.5, 5 ) && tiny.contains( 2.5, 5 ) && !tiny.contains( 2.5, 1 ) && tiny.contains( 0.2, 1 ),
                  "a gene shorter than its head is a triangle" );
        ok &= ck( ( GeneTrack.arrow( 0, 0, 0, 10, 1 ) == null ) && ( GeneTrack.arrow( 0, 0, 5, 0, 1 ) == null )
                && ( GeneTrack.arrow( Double.NaN, 0, 5, 5, 1 ) == null ) && ( GeneTrack.arrow( 0, 0, Double.POSITIVE_INFINITY, 5, 1 ) == null ),
                  "a degenerate box draws nothing" );
        return ok;
    }

    private static Gene gene( final String source, final String value ) {
        return new Gene( 0, GeneRegions.parseSequenceLocation( "c:11-1010(-)" ), "abcD", "", "Some product", source, value,
                         new ArrayList<String>() );
    }

    private static boolean references() {
        boolean ok = true;
        // a gene's click goes where its accession goes in Display Node Data: one rule (NodeDataLinks)
        final String[] bv = GeneTrack.reference( gene( "BV-BRC", "fig|1000.1.peg.1" ) );
        ok &= ck( ( bv != null ) && bv[ 0 ].equals( "https://www.bv-brc.org/view/Feature/fig%7C1000.1.peg.1" ) && bv[ 1 ].equals( "BV-BRC" ),
                  "a BV-BRC feature: " + ( ( bv == null ) ? null : bv[ 0 ] ) );
        try {
            new java.net.URI( bv[ 0 ] ); // what the launcher builds: a bare '|' is refused there
        }
        catch ( final Exception e ) {
            ok = ck( false, "the BV-BRC address must be one the browser launcher takes: " + e );
        }
        ok &= ck( GeneTrack.reference( gene( "PATRIC", "fig|83332.12.peg.1234" ) )[ 1 ].equals( "BV-BRC" ), "PATRIC is BV-BRC" );
        final String[] nc = GeneTrack.reference( gene( "RefSeq", "WP_100002001.1" ) );
        ok &= ck( ( nc != null ) && nc[ 0 ].equals( "https://www.ncbi.nlm.nih.gov/protein/WP_100002001.1" ) && nc[ 1 ].equals( "NCBI" ),
                  "an NCBI protein" );
        final String[] up = GeneTrack.reference( gene( "UniProt", "P38398" ) );
        ok &= ck( ( up != null ) && up[ 1 ].equals( "UniProt" ) && up[ 0 ].equals( NodeDataLinks.accessionUrl( "P38398", "UniProt", "protein" ) ),
                  "a UniProt accession opens UniProt" );
        ok &= ck( ( GeneTrack.reference( gene( null, null ) ) == null ) && ( GeneTrack.reference( null ) == null )
                && ( GeneTrack.reference( gene( "mine", "g1" ) ) == null ) && ( GeneTrack.reference( gene( "ncbi", "  " ) ) == null ),
                  "no accession, an unknown source, an empty value: no link" );
        ok &= ck( ( GeneTrack.reference( gene( "", "fig|1.2.peg.3" ) ) == null ) && ( GeneTrack.reference( gene( "mine", "fig|1.2.peg.3" ) ) == null ),
                  "a fig| id that names no source, or another, is not guessed at" );
        ok &= ck( ( GeneTrack.reference( gene( "PATRIC", "x y" ) ) == null ) && ( GeneTrack.reference( gene( "BV-BRC", "KJ473821" ) ) == null ),
                  "under BV-BRC only a feature id links" );
        return ok;
    }

    private static boolean inkAndReadout() {
        boolean ok = true;
        ok &= ck( GeneTrack.labelInk( new Color( 0xEDC948 ) ).equals( new Color( 0x141a1d ) )
                && GeneTrack.labelInk( new Color( 0x4E79A7 ) ).equals( Color.WHITE ), "dark ink on a light arrow, white on a dark one" );
        ok &= ck( GeneTrack.outline( new Color( 200, 100, 10 ) ).equals( new Color( 140, 70, 7 ) ), "the outline is 30% darker" );
        final String text = GeneTrack.readout( gene( "BV-BRC", "fig|1000.1.peg.1" ), "fam:F001", "S01", true );
        ok &= ck( text.equals( "Gene: abcD\nProduct: Some product\nFamily: fam:F001\nLocation: c:11-1010(-) (the row is mirrored)\n"
                + "Length: 1,000 bp\nTip: S01\nAccession [BV-BRC]: fig|1000.1.peg.1\nClick: the BV-BRC entry" ), "the readout: " + text );
        final Gene bare = new Gene( 0, GeneRegions.parseSequenceLocation( "c:5-9(+)" ), "", "", "", null, null, new ArrayList<String>() );
        ok &= ck( GeneTrack.readout( bare, null, "", false ).equals( "Gene: (unnamed)\nLocation: c:5-9(+)\nLength: 5 bp" ),
                  "a gene with nothing but its place: " + GeneTrack.readout( bare, null, "", false ) );
        ok &= ck( ( GeneTrack.LabelMode.of( "legend" ) == GeneTrack.LabelMode.LEGEND ) && ( GeneTrack.LabelMode.of( " Genes " ) == GeneTrack.LabelMode.GENES )
                && ( GeneTrack.LabelMode.of( "other" ) == null ) && ( GeneTrack.LabelMode.of( null ) == null ), "the figure's words" );
        return ok;
    }

    // ---- the track in the window --------------------------------------------------------------------------------

    private static MainFrame open( final String path ) throws Exception {
        final Phylogeny phy = FigureRenderer.readTrees( new File( System.getProperty( "user.dir" ), path ) )[ 0 ];
        final MainFrame[] mf = new MainFrame[ 1 ];
        SwingUtilities.invokeAndWait( () -> {
            mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] {}, new Configuration(), "gene track" );
            AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { phy }, "gene track", path, mf[ 0 ].getConfiguration(),
                                           mf[ 0 ].getMainPanel() );
            mf[ 0 ]._window.setSize( 1300, 850 );
            mf[ 0 ]._window.validate();
        } );
        return mf[ 0 ];
    }

    private static BufferedImage paint( final MainFrame mf, final TreePanel tp ) {
        mf.showWhole();
        tp.paintImmediately( 0, 0, tp.getWidth(), tp.getHeight() );
        tp.paintImmediately( 0, 0, tp.getWidth(), tp.getHeight() );
        final BufferedImage img = new BufferedImage( tp.getWidth(), tp.getHeight(), BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = img.createGraphics();
        tp.printAll( g ); // a screen paint: it leaves the arrows it drew for the hover
        g.dispose();
        return img;
    }

    private static List<GeneHit> of( final TreePanel tp, final String symbol ) {
        final List<GeneHit> out = new ArrayList<>();
        for( final GeneHit h : tp.geneHitsForTest() ) {
            if ( h.gene.symbol.equals( symbol ) ) {
                out.add( h );
            }
        }
        return out;
    }

    /** Where the anchors stand along their rows: x (root left), y (root top / bottom), the distance from the ring's
     *  centre (circular) or from the tip (unrooted). */
    private static double[] anchorPlaces( final TreePanel tp, final Object[] layout ) {
        final List<GeneHit> f = of( tp, "synF" );
        final double[] at = new double[ f.size() ];
        final PhylogenyNode root = tp.getPhylogeny().getRoot();
        for( int i = 0; i < at.length; ++i ) {
            final java.awt.geom.Point2D m = f.get( i ).middle;
            if ( layout[ 1 ] == PHYLOGENY_GRAPHICS_TYPE.CIRCULAR ) {
                at[ i ] = Math.hypot( m.getX() - root.getXcoord(), m.getY() - root.getYcoord() );
            }
            else if ( layout[ 1 ] == PHYLOGENY_GRAPHICS_TYPE.UNROOTED ) {
                at[ i ] = Math.hypot( m.getX() - f.get( i ).tip.getXcoord(), m.getY() - f.get( i ).tip.getYcoord() );
            }
            else {
                at[ i ] = ( layout[ 2 ] == TREE_ORIENTATION.ROOT_LEFT ) ? m.getX() : m.getY();
            }
        }
        return at;
    }

    private static double spread( final double[] v ) {
        double min = Double.POSITIVE_INFINITY, max = Double.NEGATIVE_INFINITY;
        for( final double d : v ) {
            min = Math.min( min, d );
            max = Math.max( max, d );
        }
        return max - min;
    }

    private static boolean inTheWindow() throws Exception {
        final MainFrame mf = open( DEMO );
        final boolean[] ok = { true };
        try {
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                final ControlPanel cp = mf.getMainPanel().getControlPanel();
                // it opens with its track: offered, ticked, names on the genes, anchored on F
                ok[ 0 ] &= ck( cp.isCheckboxRowVisibleForTest( DisplayOption.SHOW_GENES ) && tp.shows( DisplayOption.SHOW_GENES )
                        && tp.treeHasGenomeRegions(), "a tree of genomes opens with the Genome Regions checkbox offered and ticked" );
                ok[ 0 ] &= ck( "fam:F006".equals( tp.geneAnchorFamily() ) && "fam".equals( tp.geneFamilyNamespace() )
                        && ( tp.getGeneLabelMode() == GeneTrack.LabelMode.GENES ), "anchored on F, families from fam, names on the genes: "
                                + tp.geneAnchorFamily() + " " + tp.geneFamilyNamespace() );
                for( final Object[] layout : LAYOUTS ) {
                    final String in = " (" + layout[ 0 ] + ")";
                    final boolean radial = layout[ 1 ] != PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR;
                    // a row is placed from whole pixels in the rectangular layouts, from the ring's centre or a tip's
                    // float coordinates in the radial ones: there "one place" is to a fraction of a pixel
                    final double one_place = radial ? 0.25 : 0.01;
                    tp.setPhylogenyGraphicsType( ( PHYLOGENY_GRAPHICS_TYPE ) layout[ 1 ] );
                    tp.setTreeOrientation( ( TREE_ORIENTATION ) layout[ 2 ] );
                    tp.setGeneLabelMode( GeneTrack.LabelMode.NONE ); // a name would sit on the pixel sampled below
                    tp.setGeneAnchor( GeneTrack.ANCHOR_AUTO );
                    final BufferedImage img = paint( mf, tp );
                    // every gene of every region, each inside the panel
                    ok[ 0 ] &= ck( ( tp.genesDrawnForTest() == 116 ) && ( tp.geneHitsForTest().size() == 116 ),
                                   "116 genes drawn" + in + ": " + tp.genesDrawnForTest() );
                    final Rectangle panel = new Rectangle( 0, 0, tp.getWidth(), tp.getHeight() );
                    int outside = 0;
                    for( final GeneHit h : tp.geneHitsForTest() ) {
                        if ( !panel.contains( h.shape.getBounds2D() ) ) {
                            ++outside;
                        }
                    }
                    ok[ 0 ] &= ck( outside == 0, outside + " arrows reach past the panel" + in );
                    if ( layout[ 1 ] == PHYLOGENY_GRAPHICS_TYPE.CIRCULAR ) {
                        // the ring is fitted to the panel's shorter side: the rows are part of it, all the way round
                        final PhylogenyNode centre = tp.getPhylogeny().getRoot();
                        final double room = Math.min( tp.getWidth(), tp.getHeight() ) / 2.0;
                        double reach = 0;
                        for( final GeneHit h : tp.geneHitsForTest() ) {
                            reach = Math.max( reach, Math.hypot( h.middle.getX() - centre.getXcoord(), h.middle.getY() - centre.getYcoord() ) );
                        }
                        ok[ 0 ] &= ck( reach < room, "the gene ring fits the panel's shorter side: reaches " + reach + " of " + room );
                    }
                    // the anchor: F in eleven rows, at one place along the row
                    final double[] anchored = anchorPlaces( tp, layout );
                    ok[ 0 ] &= ck( ( anchored.length == 11 ) && ( spread( anchored ) < one_place ),
                                   "the anchor gene stands at one place in all eleven rows" + in + ": spread " + spread( anchored ) );
                    // an arrow under the pointer is found, and is itself
                    final GeneHit a = of( tp, "synA" ).get( 0 );
                    final GeneHit found = tp.geneAt( ( int ) Math.round( a.middle.getX() ), ( int ) Math.round( a.middle.getY() ) );
                    ok[ 0 ] &= ck( ( found != null ) && ( found.gene == a.gene ), "the arrow under the pointer is found" + in );
                    ok[ 0 ] &= ck( tp.geneAt( 2, 2 ) == null, "no arrow in the panel's corner" + in );
                    // colours by family: F is the sixth shared family; X is unique to one genome, Y has none
                    ok[ 0 ] &= ck( near( pixel( img, of( tp, "synF" ).get( 0 ) ), AptxUtil.paletteColor( 5 ) ),
                                   "F wears the sixth palette colour" + in + ": " + pixel( img, of( tp, "synF" ).get( 0 ) ) );
                    if ( !radial ) { // (on a spoke these two short genes are a few px of outline: nothing to sample)
                        ok[ 0 ] &= ck( near( pixel( img, of( tp, "intX" ).get( 0 ) ), GeneTrack.SINGLETON_COLOR ),
                                       "a family of one genome is grey" + in + ": " + pixel( img, of( tp, "intX" ).get( 0 ) ) );
                        ok[ 0 ] &= ck( near( pixel( img, of( tp, "" ).get( 0 ) ), GeneTrack.NO_FAMILY_COLOR ),
                                       "a gene without a family is lighter grey" + in + ": " + pixel( img, of( tp, "" ).get( 0 ) ) );
                    }
                    // no anchor: the rows are left-aligned and F no longer lines up; auto brings the line-up back
                    tp.setGeneAnchor( GeneTrack.ANCHOR_NONE );
                    paint( mf, tp );
                    ok[ 0 ] &= ck( ( tp.geneAnchorFamily() == null ) && ( spread( anchorPlaces( tp, layout ) ) > 3 ),
                                   "without an anchor F does not line up" + in + ": spread " + spread( anchorPlaces( tp, layout ) ) );
                    tp.setGeneAnchor( GeneTrack.ANCHOR_AUTO );
                    paint( mf, tp );
                    ok[ 0 ] &= ck( spread( anchorPlaces( tp, layout ) ) < one_place, "auto anchors again" + in + ": spread "
                            + spread( anchorPlaces( tp, layout ) ) );
                    // switched off: nothing drawn, nothing to find
                    cp.setCheckbox( DisplayOption.SHOW_GENES, false );
                    paint( mf, tp );
                    ok[ 0 ] &= ck( ( tp.genesDrawnForTest() == 0 ) && tp.geneHitsForTest().isEmpty(), "switched off, no arrows" + in );
                    cp.setCheckbox( DisplayOption.SHOW_GENES, true );
                }
                // root at the left again, for the rest
                tp.setPhylogenyGraphicsType( PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
                tp.setTreeOrientation( TREE_ORIENTATION.ROOT_LEFT );
                paint( mf, tp );
                // the mirrored row: S06 carries the region on the minus strand; flipped, its F points right like S01's
                boolean flipped_seen = false;
                for( final GeneHit h : of( tp, "synF" ) ) {
                    if ( h.flipped ) {
                        flipped_seen = true;
                        ok[ 0 ] &= ck( h.gene.strand == '-', "a mirrored row is one whose anchor is on the minus strand" );
                    }
                }
                ok[ 0 ] &= ck( flipped_seen, "S06's row is mirrored" );
                // the track stands to the right of every tip's name: no arrow left of the deepest tip
                double deepest = 0;
                for( final PhylogenyNode n : tp.getPhylogeny().getExternalNodes() ) {
                    deepest = Math.max( deepest, n.getXcoord() );
                }
                for( final GeneHit h : tp.geneHitsForTest() ) {
                    ok[ 0 ] &= ck( h.shape.getBounds2D().getMinX() > ( deepest + 20 ), "an arrow stands in the tree's or the names' room" );
                }
                // the legend: the eleven shared families, then the two grey rows; only in its mode
                ok[ 0 ] &= ck( tp.geneLegendBoundsForTest() == null, "no legend while the names are not in one" );
                tp.setGeneLabelMode( GeneTrack.LabelMode.LEGEND );
                paint( mf, tp );
                final List<String> rows = tp.geneLegendRowsForTest();
                ok[ 0 ] &= ck( ( rows.size() == 13 ) && rows.contains( "Replication initiation protein (10)" )
                        && rows.contains( "Molecular chaperone (11)" ) && rows.get( 11 ).equals( "unique to one genome (1)" )
                        && rows.get( 12 ).equals( "no family (1)" ), "the legend's rows: " + rows );
                ok[ 0 ] &= ck( ( tp.geneLegendBoundsForTest() != null )
                        && new Rectangle( 0, 0, tp.getWidth(), tp.getHeight() ).contains( tp.geneLegendBoundsForTest() ),
                               "the legend is drawn, inside the panel: " + tp.geneLegendBoundsForTest() );
                // a collapsed clade's rows go with its tips
                PhylogenyNode s01 = null;
                for( final PhylogenyNode n : tp.getPhylogeny().getExternalNodes() ) {
                    if ( n.getName().endsWith( "S01" ) ) {
                        s01 = n;
                    }
                }
                final PhylogenyNode pair = s01.getParent();
                tp.collapse( pair ); // S01 + S02: 11 + 11 genes
                paint( mf, tp );
                ok[ 0 ] &= ck( tp.genesDrawnForTest() == ( 116 - 22 ), "a collapsed clade's two rows are gone: " + tp.genesDrawnForTest() );
                tp.collapse( pair ); // and back
                paint( mf, tp );
                ok[ 0 ] &= ck( tp.genesDrawnForTest() == 116, "uncollapsed, all rows again: " + tp.genesDrawnForTest() );
                // a collapsed clade's rows do not set the scale either: S08 reaches furthest left, and without it
                // (and S07) the rows that stay are drawn larger
                final double with_s08 = span( of( tp, "synA" ).get( 0 ), of( tp, "synK" ).get( 0 ) );
                PhylogenyNode s08 = null;
                for( final PhylogenyNode n : tp.getPhylogeny().getExternalNodes() ) {
                    if ( n.getName().endsWith( "S08" ) ) {
                        s08 = n;
                    }
                }
                final PhylogenyNode other_pair = s08.getParent();
                tp.collapse( other_pair );
                paint( mf, tp );
                final double without_s08 = span( of( tp, "synA" ).get( 0 ), of( tp, "synK" ).get( 0 ) );
                ok[ 0 ] &= ck( ( tp.genesDrawnForTest() == ( 116 - 23 ) ) && ( without_s08 > ( with_s08 * 1.03 ) ),
                               "hidden rows leave the scale to the rows shown: " + with_s08 + " -> " + without_s08 + ", drawn "
                                       + tp.genesDrawnForTest() );
                tp.collapse( other_pair );
                paint( mf, tp );
                // the other family namespace: the colours and the anchor follow it -- an anchor of the OLD namespace
                // is dropped for the new one's own
                tp.setGeneAnchor( "fam:F002" );
                tp.setGeneFamilyNamespace( "plf" );
                ok[ 0 ] &= ck( "plf:P005".equals( tp.geneAnchorFamily() ) && "plf".equals( tp.getGeneFamilyNamespaceSetting() ),
                               "families from plf anchor on P005: " + tp.geneAnchorFamily() );
                // the automatic choices are remembered (a paint asks for them often) but follow an EDIT, and an Undo:
                // six of the eleven synF genes lose their fam family (F006), so F006 is single-copy in only five
                // genomes (under half: it cannot anchor) and fam (109 genes) falls behind plf (114)
                tp.setGeneFamilyNamespace( null );
                ok[ 0 ] &= ck( "fam".equals( tp.geneFamilyNamespace() ) && "fam:F006".equals( tp.geneAnchorFamily() ), "before the edit: fam, F006" );
                tp.pushUndoCheckpoint( "drop F006" );
                int dropped = 0;
                for( final PhylogenyNode n : tp.getPhylogeny().getExternalNodes() ) {
                    for( int i = 0; ( n.getNodeData().getSequences() != null ) && ( i < n.getNodeData().getSequences().size() ) && ( dropped < 6 ); ++i ) {
                        // written as an editor writes: a NEW sequence in the node's list (a sequence's copy shares its
                        // annotation set -- Sequence.copy is "not a deep copy" -- so an in-place removal would reach
                        // the undo snapshot too)
                        final org.forester.phylogeny.data.Sequence seq = n.getNodeData().getSequence( i );
                        if ( !hasRef( seq, "fam:F006" ) ) {
                            continue;
                        }
                        try {
                            final org.forester.phylogeny.data.Sequence edited = new org.forester.phylogeny.data.Sequence();
                            edited.setName( seq.getName() );
                            edited.setGeneName( seq.getGeneName() );
                            edited.setSymbol( seq.getSymbol() );
                            edited.setLocation( seq.getLocation() );
                            edited.setType( seq.getType() );
                            edited.setAccession( seq.getAccession() );
                            for( final org.forester.phylogeny.data.Annotation an : seq.getAnnotations() ) {
                                if ( !"fam:F006".equals( an.getRef() ) ) {
                                    edited.addAnnotation( an );
                                }
                            }
                            n.getNodeData().getSequences().set( i, edited );
                            ++dropped;
                        }
                        catch ( final Exception e ) {
                            ok[ 0 ] &= ck( false, "the edit: " + e );
                        }
                    }
                }
                tp.setEdited( true ); // what every editor does after writing (EditFollowersTest)
                final List<GeneRegions.Region> fresh = new ArrayList<>();
                for( final PhylogenyNode n : tp.getPhylogeny().getExternalNodes() ) {
                    if ( GeneRegions.geneRegionOf( n ) != null ) {
                        fresh.add( GeneRegions.geneRegionOf( n ) );
                    }
                }
                ok[ 0 ] &= ck( ( dropped == 6 ) && "plf".equals( tp.geneFamilyNamespace() )
                        && java.util.Objects.equals( GeneRegions.geneDefaultAnchor( fresh, "plf" ), tp.geneAnchorFamily() ),
                               "after the edit the automatic prefix is read again: " + dropped + " dropped, " + tp.geneFamilyNamespace() );
                tp.setGeneFamilyNamespace( "fam" ); // the anchor remembered for fam before the edit was F006
                final String fam_now = GeneRegions.geneDefaultAnchor( fresh, "fam" );
                ok[ 0 ] &= ck( !"fam:F006".equals( fam_now ) && java.util.Objects.equals( fam_now, tp.geneAnchorFamily() ),
                               "after the edit the automatic anchor is read again: " + tp.geneAnchorFamily() + ", fresh " + fam_now );
                tp.setGeneFamilyNamespace( null );
                mf.undo(); // Edit > Undo: the tree before the edit comes back
                ok[ 0 ] &= ck( "fam".equals( tp.geneFamilyNamespace() ) && "fam:F006".equals( tp.geneAnchorFamily() ),
                               "after Undo: fam, F006 again: " + tp.geneFamilyNamespace() + ", " + tp.geneAnchorFamily() );
                tp.setGeneFamilyNamespace( "plf" );
                // the settings travel with a figure...
                tp.setGeneAnchor( "plf:P001" );
                final String figure = FigureSpec.capture( tp ).toString();
                final FigureSpec saved = FigureSpec.capture( tp );
                ok[ 0 ] &= ck( "plf:P001".equals( saved.get( "geneanchor" ) ) && "plf".equals( saved.get( "genefamily" ) )
                        && "legend".equals( saved.get( "genelabels" ) ) && "true".equals( saved.get( "show.SHOW_GENES" ) ),
                               "the figure names the track's settings: " + figure );
                // ...Reset puts them back...
                tp.resetColorStateToDefaults();
                ok[ 0 ] &= ck( GeneTrack.ANCHOR_AUTO.equals( tp.getGeneAnchor() ) && ( tp.getGeneFamilyNamespaceSetting() == null )
                        && ( tp.getGeneLabelMode() == GeneTrack.LabelMode.GENES ) && ( tp.geneTrackWidthSettingForTest() < 0 )
                        && "fam:F006".equals( tp.geneAnchorFamily() ), "Reset: automatic anchor and families, names on the genes" );
                // ...and the figure brings them back
                saved.applyTo( tp );
                ok[ 0 ] &= ck( "plf:P001".equals( tp.getGeneAnchor() ) && "plf".equals( tp.getGeneFamilyNamespaceSetting() )
                        && ( tp.getGeneLabelMode() == GeneTrack.LabelMode.LEGEND ), "the figure applied: " + tp.getGeneAnchor() );
                tp.resetColorStateToDefaults();
                // the width: one step wider is x 1.2, and the drawn track grows with it
                paint( mf, tp );
                final double w0 = tp.geneTrackWidth();
                final double span0 = span( of( tp, "synA" ).get( 0 ), of( tp, "synK" ).get( 0 ) );
                ok[ 0 ] &= ck( tp.stepGeneTrackWidth( true ) && ( Math.abs( tp.geneTrackWidth() - ( w0 * 1.2 ) ) < 1e-9 ), "one step wider" );
                paint( mf, tp );
                final double span1 = span( of( tp, "synA" ).get( 0 ), of( tp, "synK" ).get( 0 ) );
                ok[ 0 ] &= ck( Math.abs( ( span1 / span0 ) - 1.2 ) < 0.02, "the drawn row grows by the step: " + ( span1 / span0 ) );
                // the track's anchors on offer: Auto first, naming its pick; None last
                final List<SettingsDialog.GeneChoice> anchors = tp.geneAnchorChoices();
                ok[ 0 ] &= ck( anchors.get( 0 ).text.equals( "Auto (synF)" ) && anchors.get( 1 ).text.equals( "synF (11/11)" )
                        && anchors.get( anchors.size() - 1 ).value.equals( GeneTrack.ANCHOR_NONE ) && ( anchors.size() == 13 ),
                               "the anchors offered: " + anchors );
                final List<SettingsDialog.GeneChoice> families = tp.geneFamilyChoices();
                ok[ 0 ] &= ck( ( families.size() == 2 ) && families.get( 0 ).text.equals( "fam (115 genes)" )
                        && families.get( 1 ).text.equals( "plf (114 genes)" ), "the family namespaces offered: " + families );
            } );
        }
        finally {
            SwingUtilities.invokeAndWait( () -> mf.dispose() );
        }
        return ok[ 0 ];
    }

    private static double span( final GeneHit a, final GeneHit k ) {
        return Math.abs( k.shape.getBounds2D().getCenterX() - a.shape.getBounds2D().getCenterX() );
    }

    private static boolean theTwin() throws Exception {
        final MainFrame mf = open( TWIN );
        final boolean[] ok = { true };
        try {
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                final ControlPanel cp = mf.getMainPanel().getControlPanel();
                ok[ 0 ] &= ck( !cp.isCheckboxRowVisibleForTest( DisplayOption.SHOW_GENES ) && !tp.shows( DisplayOption.SHOW_GENES )
                        && !tp.treeHasGenomeRegions(), "one located gene a tip: the track is not offered" );
                cp.setCheckbox( DisplayOption.SHOW_GENES, true ); // even switched on (a figure could), it draws nothing
                for( final Object[] layout : LAYOUTS ) {
                    tp.setPhylogenyGraphicsType( ( PHYLOGENY_GRAPHICS_TYPE ) layout[ 1 ] );
                    tp.setTreeOrientation( ( TREE_ORIENTATION ) layout[ 2 ] );
                    paint( mf, tp );
                    ok[ 0 ] &= ck( ( tp.genesDrawnForTest() == 0 ) && !tp.genesDrawnInCurrentLayout(),
                                   "no gene track on a gene-family tree (" + layout[ 0 ] + ")" );
                }
            } );
        }
        finally {
            SwingUtilities.invokeAndWait( () -> mf.dispose() );
        }
        return ok[ 0 ];
    }

    /**
     * Settings &gt; Layout &gt; Genome Regions and the gene-family legend, on the demo with its twin in a second tab:
     * the real dialog, opened and registered as the Settings menu does, driven through its own lists and buttons.
     */
    private static boolean settingsAndLegend() throws Exception {
        final MainFrame mf = open( DEMO );
        final boolean[] ok = { true };
        final SettingsDialog[] dlg = { null };
        try {
            final Phylogeny twin = FigureRenderer.readTrees( new File( System.getProperty( "user.dir" ), TWIN ) )[ 0 ];
            SwingUtilities.invokeAndWait( () -> {
                AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { twin }, "twin", TWIN, mf.getConfiguration(), mf.getMainPanel() );
                mf.getMainPanel().getTabbedPane().setSelectedIndex( 0 );
                dlg[ 0 ] = new SettingsDialog( mf );
                mf.setOpenSettingsDialog( dlg[ 0 ] );
                dlg[ 0 ].setLocation( -20000, -20000 );
                dlg[ 0 ].setVisible( true ); // modeless; a tab switch re-seeds only a SHOWING dialog
            } );
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel genomes = mf.getMainPanel().getTreePanels().get( 0 );
                final TreePanel other = mf.getMainPanel().getTreePanels().get( 1 );
                final JComboBox<GeneTrack.LabelMode> labels = dlg[ 0 ].geneLabelsComboForTest();
                final JComboBox<SettingsDialog.GeneChoice> anchor = dlg[ 0 ].geneAnchorComboForTest();
                final JComboBox<SettingsDialog.GeneChoice> family = dlg[ 0 ].geneFamilyComboForTest();
                ok[ 0 ] &= ck( ( mf.getCurrentTreePanel() == genomes ) && dlg[ 0 ].isShowing() && labels.isEnabled()
                        && anchor.isEnabled() && family.isEnabled(), "the dialog is open on the genome tree, its lists live" );
                ok[ 0 ] &= ck( ( genomes.getGeneLabelMode() == GeneTrack.LabelMode.GENES ) && GeneTrack.ANCHOR_AUTO.equals( genomes.getGeneAnchor() )
                        && ( genomes.getGeneFamilyNamespaceSetting() == null ), "filling the lists wrote nothing onto the tab: "
                                + genomes.getGeneAnchor() + ", " + genomes.getGeneFamilyNamespaceSetting() );
                // seeded from the tab: names on the genes, anchor automatic, families from fam (of two prefixes)
                ok[ 0 ] &= ck( ( labels.getSelectedItem() == GeneTrack.LabelMode.GENES ) && ( anchor.getItemCount() == 13 )
                        && GeneTrack.ANCHOR_AUTO.equals( value( anchor ) ) && ( family.getItemCount() == 2 ) && "fam".equals( value( family ) ),
                               "seeded: " + labels.getSelectedItem() + ", " + anchor.getItemCount() + " anchors, " + value( anchor ) + ", " + value( family ) );
                // each list sets the tab
                labels.setSelectedItem( GeneTrack.LabelMode.LEGEND );
                ok[ 0 ] &= ck( genomes.getGeneLabelMode() == GeneTrack.LabelMode.LEGEND, "Gene names: In a legend" );
                ok[ 0 ] &= ck( pick( anchor, "fam:F002" ) && "fam:F002".equals( genomes.getGeneAnchor() )
                        && "fam:F002".equals( genomes.geneAnchorFamily() ), "Anchor gene: fam:F002, " + genomes.getGeneAnchor() );
                ok[ 0 ] &= ck( pick( anchor, GeneTrack.ANCHOR_NONE ) && GeneTrack.ANCHOR_NONE.equals( genomes.getGeneAnchor() ), "Anchor gene: None" );
                ok[ 0 ] &= ck( pick( family, "plf" ) && "plf".equals( genomes.getGeneFamilyNamespaceSetting() )
                        && GeneTrack.ANCHOR_AUTO.equals( genomes.getGeneAnchor() ), "Gene families from plf: the anchor goes back to automatic" );
                boolean plf_only = anchor.getItemCount() > 2;
                for( int i = 0; i < anchor.getItemCount(); ++i ) {
                    plf_only &= !anchor.getItemAt( i ).value.startsWith( "fam:" );
                }
                ok[ 0 ] &= ck( plf_only && GeneTrack.ANCHOR_AUTO.equals( value( anchor ) ) && "plf".equals( value( family ) ),
                               "the anchor list follows the prefix: " + anchor.getItemCount() + " anchors, none of fam" );
                paint( mf, genomes );
                final double w0 = genomes.geneTrackWidth();
                final AbstractButton wider = button( dlg[ 0 ], "Wider" );
                final AbstractButton narrower = button( dlg[ 0 ], "Narrower" );
                ok[ 0 ] &= ck( ( wider != null ) && ( narrower != null ), "the dialog has Wider and Narrower" );
                if ( ( wider == null ) || ( narrower == null ) ) {
                    return;
                }
                wider.doClick();
                ok[ 0 ] &= ck( Math.abs( genomes.geneTrackWidth() - ( w0 * 1.2 ) ) < 1e-9, "Wider: one step, x 1.2: " + w0 + " -> " + genomes.geneTrackWidth() );
                narrower.doClick();
                ok[ 0 ] &= ck( Math.abs( genomes.geneTrackWidth() - ( w0 * 1.2 * 0.8 ) ) < 1e-9, // the domain track's d+ / d- steps
                               "Narrower: one step, x 0.8: " + genomes.geneTrackWidth() );
                // a tab switch re-seeds the lists from the tab in front -- a tree that is not one of genomes greys
                // them -- and writes nothing onto that tab
                mf.getMainPanel().getTabbedPane().setSelectedIndex( 1 );
                ok[ 0 ] &= ck( ( mf.getCurrentTreePanel() == other ) && !labels.isEnabled() && !anchor.isEnabled() && !family.isEnabled()
                        && ( anchor.getItemCount() == 0 ) && ( family.getItemCount() == 0 ) && ( labels.getSelectedItem() == GeneTrack.LabelMode.GENES ),
                               "on the twin the lists are greyed and empty, names show its own setting" );
                ok[ 0 ] &= ck( ( other.getGeneLabelMode() == GeneTrack.LabelMode.GENES ) && GeneTrack.ANCHOR_AUTO.equals( other.getGeneAnchor() )
                        && ( other.getGeneFamilyNamespaceSetting() == null ), "the switch wrote nothing onto the twin" );
                mf.getMainPanel().getTabbedPane().setSelectedIndex( 0 );
                ok[ 0 ] &= ck( ( labels.getSelectedItem() == GeneTrack.LabelMode.LEGEND ) && "plf".equals( value( family ) )
                        && GeneTrack.ANCHOR_AUTO.equals( value( anchor ) ) && labels.isEnabled(), "back on the genomes the lists show its settings" );
                ok[ 0 ] &= ck( ( genomes.getGeneLabelMode() == GeneTrack.LabelMode.LEGEND ) && "plf".equals( genomes.getGeneFamilyNamespaceSetting() ),
                               "and the round trip changed none of them" );
                // the legend: in the legend column while it stands where it was put by default
                genomes.setReserveLegendColumn( true );
                paint( mf, genomes );
                final Rectangle home = genomes.geneLegendBoundsForTest();
                final Rectangle vp = genomes.getVisibleRect();
                if ( home == null ) {
                    ok[ 0 ] &= ck( false, "the legend is drawn" );
                    return;
                }
                ok[ 0 ] &= ck( genomes.legendColumnReserve() >= home.width, "the column holds the legend: " + genomes.legendColumnReserve() + " >= " + home.width );
                ok[ 0 ] &= ck( genomes.isOnGeneLegend( at( genomes, home.x + ( home.width / 2 ), home.y + 3, 1 ) )
                        && genomes.isOnAnyLegend( at( genomes, home.x + ( home.width / 2 ), home.y + 3, 1 ) )
                        && !genomes.isOnGeneLegend( at( genomes, vp.x + 5, vp.y + 5, 1 ) ), "the legend is hit where it is drawn, only there" );
                // grabbed 10, 5 inside and dropped near the top left of the view, by the panel's own mouse listener
                final MouseListener ml = new MouseListener( genomes );
                drag( ml, genomes, home.x + 10, home.y + 5, vp.x + 10 + 40, vp.y + 5 + 30 );
                paint( mf, genomes );
                final Rectangle moved = genomes.geneLegendBoundsForTest();
                ok[ 0 ] &= ck( ( moved != null ) && ( Math.abs( moved.x - ( vp.x + 40 ) ) <= 1 ) && ( Math.abs( moved.y - ( vp.y + 30 ) ) <= 1 ),
                               "the legend follows the drag: " + moved + " (home " + home + "), view at " + vp.x + "," + vp.y );
                final Rectangle grab = ( moved != null ) ? moved : home; // a failed drag must not end the checks below
                ok[ 0 ] &= ck( genomes.legendColumnReserve() == 0, "a dragged legend asks for no column: " + genomes.legendColumnReserve() );
                // a double click sends it home, and the column comes back
                doubleClick( ml, genomes, grab.x + 5, grab.y + 5 );
                paint( mf, genomes );
                final Rectangle back = genomes.geneLegendBoundsForTest();
                ok[ 0 ] &= ck( ( back != null ) && ( Math.abs( back.x - home.x ) <= 1 ) && ( Math.abs( back.y - home.y ) <= 1 )
                        && ( genomes.legendColumnReserve() >= home.width ), "a double click: home again " + back + ", column " + genomes.legendColumnReserve() );
                // dragged again, Reset forgets where it was put
                final Rectangle from = ( back != null ) ? back : home;
                drag( ml, genomes, from.x + 10, from.y + 5, vp.x + 10 + 40, vp.y + 5 + 30 );
                mf.resetToDefaults(); // Settings > Reset to Defaults
                genomes.setGeneFamilyNamespace( "plf" ); // the legend measured at home listed plf's families
                genomes.setGeneLabelMode( GeneTrack.LabelMode.LEGEND );
                paint( mf, genomes );
                final Rectangle after_reset = genomes.geneLegendBoundsForTest();
                ok[ 0 ] &= ck( ( after_reset != null ) && ( Math.abs( after_reset.x - home.x ) <= 1 ) && ( Math.abs( after_reset.y - home.y ) <= 1 ),
                               "after Reset the legend stands at home: " + after_reset );
            } );
        }
        finally {
            SwingUtilities.invokeAndWait( () -> {
                if ( dlg[ 0 ] != null ) {
                    dlg[ 0 ].dispose();
                }
                mf.dispose();
            } );
        }
        return ok[ 0 ];
    }

    private static boolean hasRef( final org.forester.phylogeny.data.Sequence seq, final String ref ) {
        if ( seq.getAnnotations() != null ) {
            for( final org.forester.phylogeny.data.Annotation an : seq.getAnnotations() ) {
                if ( ref.equals( an.getRef() ) ) {
                    return true;
                }
            }
        }
        return false;
    }

    private static String value( final JComboBox<SettingsDialog.GeneChoice> combo ) {
        final SettingsDialog.GeneChoice c = ( SettingsDialog.GeneChoice ) combo.getSelectedItem();
        return ( c == null ) ? null : c.value;
    }

    /** Selects the list's entry for {@code value} as a user would; false when the list has none. */
    private static boolean pick( final JComboBox<SettingsDialog.GeneChoice> combo, final String value ) {
        for( int i = 0; i < combo.getItemCount(); ++i ) {
            if ( combo.getItemAt( i ).value.equals( value ) ) {
                combo.setSelectedIndex( i );
                return true;
            }
        }
        return false;
    }

    private static AbstractButton button( final Container c, final String text ) {
        for( final Component k : c.getComponents() ) {
            if ( ( k instanceof AbstractButton ) && text.equals( ( ( AbstractButton ) k ).getText() ) ) {
                return ( AbstractButton ) k;
            }
            if ( k instanceof Container ) {
                final AbstractButton b = button( ( Container ) k, text );
                if ( b != null ) {
                    return b;
                }
            }
        }
        return null;
    }

    /** A press, a move and a release with the left button, as the panel's mouse listener receives them. */
    private static void drag( final MouseListener ml, final TreePanel tp, final int x0, final int y0, final int x1, final int y1 ) {
        ml.mousePressed( new MouseEvent( tp, MouseEvent.MOUSE_PRESSED, System.currentTimeMillis(), java.awt.event.InputEvent.BUTTON1_DOWN_MASK, x0, y0, 1, false ) );
        ml.mouseDragged( new MouseEvent( tp, MouseEvent.MOUSE_DRAGGED, System.currentTimeMillis(), java.awt.event.InputEvent.BUTTON1_DOWN_MASK, x1, y1, 1, false ) );
        ml.mouseReleased( new MouseEvent( tp, MouseEvent.MOUSE_RELEASED, System.currentTimeMillis(), 0, x1, y1, 1, false ) );
    }

    /** A double click as the toolkit delivers it: press, release, click, then the same with a click count of two. */
    private static void doubleClick( final MouseListener ml, final TreePanel tp, final int x, final int y ) {
        for( int n = 1; n <= 2; ++n ) {
            ml.mousePressed( new MouseEvent( tp, MouseEvent.MOUSE_PRESSED, System.currentTimeMillis(), java.awt.event.InputEvent.BUTTON1_DOWN_MASK, x, y, n, false ) );
            ml.mouseReleased( new MouseEvent( tp, MouseEvent.MOUSE_RELEASED, System.currentTimeMillis(), 0, x, y, n, false ) );
            ml.mouseClicked( new MouseEvent( tp, MouseEvent.MOUSE_CLICKED, System.currentTimeMillis(), 0, x, y, n, false ) );
        }
    }

    private static MouseEvent at( final TreePanel tp, final int x, final int y, final int clicks ) {
        return new MouseEvent( tp, ( clicks > 1 ) ? MouseEvent.MOUSE_CLICKED : MouseEvent.MOUSE_PRESSED, System.currentTimeMillis(), 0, x, y,
                               clicks, false );
    }

    /**
     * The circular gene ring past a domain ring, where the longest label and the widest architecture belong to
     * DIFFERENT tips: the ring must be reserved as the SUM of the two maxima plus the gene ring (a per-tip maximum of
     * label + architecture under-reserves by ~40 px here and pushes the rows off the panel). The demo with one tip
     * renamed longer and another, short-named, given a 1,000-residue architecture on its first sequence; the tree's
     * share at its least (0.25) so that its floor does not decide the radius (at the default 0.4 the tree keeps its share
     * and the outer rings run off the panel BY DESIGN -- they would with either reservation).
     */
    private static boolean ringBesideDomains() throws Exception {
        final Phylogeny phy = FigureRenderer.readTrees( new File( System.getProperty( "user.dir" ), DEMO ) )[ 0 ];
        for( final PhylogenyNode n : phy.getExternalNodes() ) {
            if ( n.getName().endsWith( "S01" ) ) {
                n.setName( "Synthobacter sp. S01 strain 7" ); // the longest label: no architecture
            }
            else if ( n.getName().endsWith( "S12" ) ) {
                final List<org.forester.phylogeny.data.PhylogenyData> d = new ArrayList<>();
                d.add( new org.forester.phylogeny.data.ProteinDomain( "Big", 1, 1000, 0.0 ) );
                n.getNodeData().getSequence().setDomainArchitecture( new org.forester.phylogeny.data.DomainArchitecture( d, 1000 ) );
            }
        }
        final MainFrame[] mf = new MainFrame[ 1 ];
        SwingUtilities.invokeAndWait( () -> {
            mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] {}, new Configuration(), "gene ring" );
            AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { phy }, "gene ring", DEMO, mf[ 0 ].getConfiguration(), mf[ 0 ].getMainPanel() );
            mf[ 0 ]._window.setSize( 1300, 850 );
            mf[ 0 ]._window.validate();
        } );
        final boolean[] ok = { true };
        try {
            // the size check below reads the window, which can say 1300 x 850 while it is still laid out at the
            // 900 x 900 it was created at: settle it first (TestWindows says why)
            TestWindows.settle( mf[ 0 ]._window, 1300, 850 );
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                final ControlPanel cp = mf[ 0 ].getMainPanel().getControlPanel();
                if ( ( mf[ 0 ]._window.getWidth() < 1300 ) || ( mf[ 0 ]._window.getHeight() < 850 ) ) {
                    System.out.println( "  [GeneTrackTest] NOT CHECKED: the gene ring beside a domain ring needs a 1300 x 850 window, the screen gave "
                            + mf[ 0 ]._window.getWidth() + " x " + mf[ 0 ]._window.getHeight() );
                    return;
                }
                cp.setCheckbox( DisplayOption.SHOW_GENES, true );
                cp.setCheckbox( DisplayOption.SHOW_DOMAIN_ARCHITECTURES, true );
                tp.setGeneLabelMode( GeneTrack.LabelMode.NONE );
                cp.treeShareSliderForTest().setValue( cp.treeShareSliderForTest().getMinimum() ); // "Tree share" at its least, as dragged
                mf[ 0 ].typeChanged( mf[ 0 ]._circular_type_cbmi ); // the Circular layout, as the menu and button choose it
                paint( mf[ 0 ], tp );
                ok[ 0 ] &= ck( ( tp.getPhylogenyGraphicsType() == PHYLOGENY_GRAPHICS_TYPE.CIRCULAR )
                        && ( Math.abs( tp.getOptions().getTreeWidthShare() - AptxConstants.TREE_WIDTH_SHARE_MIN ) < 1e-9 ),
                               "precondition: circular, the tree's share at its least when measured: " + tp.getOptions().getTreeWidthShare() );
                ok[ 0 ] &= ck( tp.domainBoxesDrawnInCurrentLayout() && ( tp.genesDrawnForTest() > 100 ),
                               "precondition: the domain ring and the gene ring are both drawn, " + tp.genesDrawnForTest() + " genes" );
                final PhylogenyNode centre = tp.getPhylogeny().getRoot();
                final double room = Math.min( tp.getWidth(), tp.getHeight() ) / 2.0;
                double reach = 0;
                for( final GeneHit h : tp.geneHitsForTest() ) {
                    final Rectangle2D b = h.shape.getBounds2D();
                    for( final double[] c : new double[][] { { b.getMinX(), b.getMinY() }, { b.getMaxX(), b.getMinY() }, { b.getMinX(), b.getMaxY() },
                            { b.getMaxX(), b.getMaxY() } } ) {
                        reach = Math.max( reach, Math.hypot( c[ 0 ] - centre.getXcoord(), c[ 1 ] - centre.getYcoord() ) );
                    }
                }
                ok[ 0 ] &= ck( reach < room, "the gene ring past the domain ring fits the panel's shorter side: reaches " + reach + " of " + room );
            } );
        }
        finally {
            SwingUtilities.invokeAndWait( () -> mf[ 0 ].dispose() );
        }
        return ok[ 0 ];
    }

    /** The colour at the middle of an arrow's box, which every arrow covers (its point is at mid height). */
    private static Color pixel( final BufferedImage img, final GeneHit h ) {
        return new Color( img.getRGB( ( int ) Math.floor( h.middle.getX() ), ( int ) Math.floor( h.middle.getY() ) ) );
    }

    private static boolean near( final Color a, final Color b ) {
        return ( Math.abs( a.getRed() - b.getRed() ) <= 6 ) && ( Math.abs( a.getGreen() - b.getGreen() ) <= 6 )
                && ( Math.abs( a.getBlue() - b.getBlue() ) <= 6 );
    }

    private static boolean ck( final boolean condition, final String what ) {
        if ( !condition ) {
            System.out.println( "  [GeneTrackTest] " + what );
        }
        return condition;
    }
}
