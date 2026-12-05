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
import java.awt.GraphicsEnvironment;
import java.awt.Graphics2D;
import java.awt.Rectangle;
import java.awt.geom.Path2D;
import java.awt.geom.Rectangle2D;
import java.awt.image.BufferedImage;
import java.io.File;
import java.util.ArrayList;
import java.util.List;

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
