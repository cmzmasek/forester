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
import java.awt.Graphics2D;
import java.awt.GraphicsEnvironment;
import java.awt.image.BufferedImage;

import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.Sequence;

/**
 * The room a FIXED-SIZE export keeps for the tree's NAME ({@code TreePanel.treeNameExportReserve}): the name, drawn
 * in the lower-left, must never print over the tree. Before the band existed it did in 16 of the 90 named demo trees
 * at the default 180 x 130 mm and in 55 at 85 x 85 mm (rectangular root-left).
 * <p>
 * Measured as the PAINT sees it: each export is laid out once and painted twice, with the name and without it (the
 * paint-only hook, so the layout is the same); the name's ink is where the two differ, and the render without it must
 * have no ink under that box. The fixture is a ladder whose root reaches the bottom row, so the root's line and the
 * last tips' branches run where the name sits -- and the test SHOWS that: with the name off (no band) there is ink in
 * that box.
 * <ul>
 * <li>root-left, at 85 x 85 mm and 180 x 130 mm: a band is kept, the name is clear of the tree;</li>
 * <li>with the scale axis and with the alignment's ruler + conservation bands at the bottom: the name is lifted over
 * them into its band (a name long enough to reach the alignment, which stands right of the labels); on screen the
 * alignment does not move the name (the window keeps no band, so a lifted name would rise into the tree);</li>
 * <li>root-top and root-bottom: no band (their fit keeps a margin below the tree), and the name is clear there too;</li>
 * <li>circular and unrooted: no band, and no name is drawn (if that changes, they need room as well);</li>
 * <li>no band on screen (the window's layout is the same with the name on and off), none with the name off, none
 * for a tree without a name.</li>
 * </ul>
 */
public final class TreeNameRoomTest {

    private static final double SCALE = 2.0;
    private static final String NAME  = "Ladder fixture whose name runs over the root";

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "TreeNameRoom: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        try {
            final boolean[] ok = { true };
            final MainFrame[] mf = new MainFrame[ 1 ];
            SwingUtilities.invokeAndWait( () -> mf[ 0 ] = MainFrameApplication
                    .createInstance( new Phylogeny[] { ladder( 40, false ) }, new Configuration(), "name room" ) );
            SwingUtilities.invokeAndWait( () -> {
                try {
                    layouts( mf[ 0 ], ok );
                    screenAndNoName( mf[ 0 ], ok );
                }
                catch ( final Throwable t ) {
                    t.printStackTrace();
                    ok[ 0 ] = TestFail.here();
                }
                finally {
                    mf[ 0 ].dispose();
                }
            } );
            alignmentBands( ok );
            geneTrackScaleBar( ok );
            return ok[ 0 ];
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
    }

    /** Every layout by NAME, at two page sizes. */
    private static void layouts( final MainFrame mf, final boolean[] ok ) {
        final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
        final ControlPanel cp = mf.getMainPanel().getControlPanel();
        final Options o = tp.getOptions();
        if ( !o.isShowTreeName() ) {
            fail( ok, "precondition: the tree name is shown by default" );
            return;
        }
        for( final String layout : new String[] { "root left", "root at top", "root at bottom", "circular",
                "unrooted" } ) {
            setLayout( mf, tp, layout );
            cp.showWhole();
            for( final double[] mm : new double[][] { { 85, 85 }, { 180, 130 } } ) {
                final String where = layout + " at " + (int) mm[ 0 ] + " x " + (int) mm[ 1 ] + " mm";
                final ExportSizeSpec spec = new ExportSizeSpec( ExportSizeSpec.Unit.MILLIMETERS, mm[ 0 ], mm[ 1 ],
                                                                300 );
                final Export e = export( tp, spec );
                if ( layout.equals( "circular" ) || layout.equals( "unrooted" ) ) {
                    if ( e.reserve != 0 ) {
                        fail( ok, where + ": no band for a layout that draws no tree name, got " + e.reserve );
                    }
                    if ( e.name_box != null ) {
                        fail( ok, where + ": a tree name is drawn now -- it needs room here too (box " + box( e )
                                + ")" );
                    }
                    continue;
                }
                if ( e.name_box == null ) {
                    fail( ok, where + ": precondition: the tree name is drawn" );
                    continue;
                }
                if ( layout.equals( "root left" ) ) {
                    if ( e.reserve <= 0 ) {
                        fail( ok, where + ": no band kept for the tree name" );
                    }
                }
                else if ( e.reserve != 0 ) {
                    fail( ok, where + ": no band in a vertical orientation (its fit keeps a margin), got " + e.reserve );
                }
                nameClear( ok, where, e );
                if ( layout.equals( "root left" ) ) {
                    // the fixture NEEDS the band: with the name off there is no band, and the tree reaches under the
                    // box the name takes
                    o.setShowTreeName( false );
                    try {
                        final Export off = export( tp, spec );
                        if ( off.reserve != 0 ) {
                            fail( ok, where + ": no band with the tree name off, got " + off.reserve );
                        }
                        if ( inkUnder( off.with, e.name_box ) == 0 ) {
                            fail( ok, where + ": fixture: without the band the tree should reach under the name's box "
                                    + box( e ) );
                        }
                    }
                    finally {
                        o.setShowTreeName( true );
                    }
                }
            }
        }
        // THE SCALE AXIS at the bottom (root-left, a phylogram): the name stands above the axis, still clear of the tree
        setLayout( mf, tp, "root left" );
        cp.setTreeDisplayType( Options.PHYLOGENY_DISPLAY_TYPE.UNALIGNED_PHYLOGRAM );
        cp.showWhole();
        final ExportSizeSpec small = new ExportSizeSpec( ExportSizeSpec.Unit.MILLIMETERS, 85, 85, 300 );
        final boolean saved_axis = o.isShowScaleAxis();
        try {
            o.setShowScaleAxis( false );
            final Export no_axis = export( tp, small );
            o.setShowScaleAxis( true );
            final Export axis = export( tp, small );
            if ( ( no_axis.name_box == null ) || ( axis.name_box == null ) ) {
                fail( ok, "scale axis: precondition: the tree name is drawn" );
            }
            else {
                if ( axis.name_box[ 3 ] >= no_axis.name_box[ 3 ] ) {
                    fail( ok, "scale axis: precondition: the axis is drawn and the name stands above it (name bottom "
                            + axis.name_box[ 3 ] + " with the axis, " + no_axis.name_box[ 3 ] + " without)" );
                }
                nameClear( ok, "scale axis", axis );
            }
        }
        finally {
            o.setShowScaleAxis( saved_axis );
        }
    }

    /** The window's own layout keeps no band, a tree without a name gets none. */
    private static void screenAndNoName( final MainFrame mf, final boolean[] ok ) {
        final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
        final Options o = tp.getOptions();
        setLayout( mf, tp, "root left" );
        mf.getMainPanel().getControlPanel().showWhole();
        tp.calcParametersForPainting( tp.getWidth(), tp.getHeight() );
        if ( tp.treeNameExportReserveForTest() != 0 ) {
            fail( ok, "on screen: no band, got " + tp.treeNameExportReserveForTest() );
        }
        final float with_name = tp.getYdistance();
        o.setShowTreeName( false );
        tp.calcParametersForPainting( tp.getWidth(), tp.getHeight() );
        final float without_name = tp.getYdistance();
        o.setShowTreeName( true );
        tp.calcParametersForPainting( tp.getWidth(), tp.getHeight() );
        if ( with_name != without_name ) {
            fail( ok, "on screen the tree name must not change the layout: row spacing " + with_name + " with it, "
                    + without_name + " without" );
        }
        final String name = tp.getPhylogeny().getName();
        tp.getPhylogeny().setName( "" );
        try {
            final Export e = export( tp, new ExportSizeSpec( ExportSizeSpec.Unit.MILLIMETERS, 85, 85, 300 ) );
            if ( e.reserve != 0 ) {
                fail( ok, "a tree without a name gets no band, got " + e.reserve );
            }
            if ( e.name_box != null ) {
                fail( ok, "precondition: a tree without a name draws none" );
            }
        }
        finally {
            tp.getPhylogeny().setName( name );
        }
    }

    /**
     * The alignment's ruler and conservation bands stand at the bottom of an export, right of the tip labels: the name
     * is lifted over them into its band. The name is long enough to reach the alignment's columns.
     */
    private static void alignmentBands( final boolean[] ok ) throws Exception {
        final Phylogeny phy = ladder( 24, true );
        phy.setName( NAME + ", and on, long enough to reach under the alignment columns at the right of this figure" );
        final MainFrame[] mf = new MainFrame[ 1 ];
        SwingUtilities.invokeAndWait( () -> mf[ 0 ] = MainFrameApplication
                .createInstance( new Phylogeny[] { phy }, new Configuration(), "name room msa" ) );
        // a tree opens WITHOUT its alignment: shown as a user shows it, by the checkbox
        SwingUtilities.invokeAndWait( () -> mf[ 0 ].getMainPanel().getControlPanel()
                .setCheckbox( DisplayOption.SHOW_MSA, true ) );
        SwingUtilities.invokeAndWait( () -> {
            try {
                final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                setLayout( mf[ 0 ], tp, "root left" );
                tp.setShowMsa( true );
                tp.getOptions().setShowMsaConservation( true );
                mf[ 0 ].getMainPanel().getControlPanel().showWhole();
                final ExportSizeSpec spec = new ExportSizeSpec( ExportSizeSpec.Unit.MILLIMETERS, 180, 130, 300 );
                final Export e = export( tp, spec );
                if ( e.name_box == null ) {
                    fail( ok, "alignment: precondition: the tree name is drawn" );
                    return;
                }
                if ( e.reserve <= 0 ) {
                    fail( ok, "alignment: no band kept for the tree name" );
                }
                // the name reaches the alignment's columns: without the lift it would sit in the ruler's row
                nameClear( ok, "alignment", e );
                // ...and the bands ARE there, under the name's row: the same export without the alignment puts the
                // name lower
                tp.setShowMsa( false );
                try {
                    final Export plain = export( tp, spec );
                    if ( ( plain.name_box == null ) || ( plain.name_box[ 3 ] <= e.name_box[ 3 ] ) ) {
                        fail( ok, "alignment: precondition: the alignment's bands lift the name (name bottom "
                                + e.name_box[ 3 ] + " with them, "
                                + ( ( plain.name_box == null ) ? "none" : String.valueOf( plain.name_box[ 3 ] ) )
                                + " without)" );
                    }
                }
                finally {
                    tp.setShowMsa( true );
                }
                // ON SCREEN the name stays where it always was: the window keeps no band, so a name lifted over the
                // alignment's bands there would rise into the tree
                final int[] screen_msa = screenNameBox( tp, 900, 600 );
                tp.setShowMsa( false );
                final int[] screen_plain;
                try {
                    screen_plain = screenNameBox( tp, 900, 600 );
                }
                finally {
                    tp.setShowMsa( true );
                }
                if ( ( screen_msa == null ) || ( screen_plain == null ) ) {
                    fail( ok, "alignment, on screen: precondition: the tree name is drawn" );
                }
                else if ( screen_msa[ 3 ] != screen_plain[ 3 ] ) {
                    fail( ok, "alignment, on screen: the tree name must not move for the alignment (name bottom "
                            + screen_msa[ 3 ] + " with it, " + screen_plain[ 3 ] + " without)" );
                }
            }
            catch ( final Throwable t ) {
                t.printStackTrace();
                ok[ 0 ] = TestFail.here();
            }
            finally {
                mf[ 0 ].dispose();
            }
        } );
    }

    /**
     * The gene track's kb scale bar hangs BELOW the last row, into the band's gap: on the genome-regions demo at
     * 85 x 85 mm a band without its gap left the bar touching the name (measured, 2026-12-11); with it the two are
     * 3.5 pt apart. Opened as a user opens it.
     */
    private static void geneTrackScaleBar( final boolean[] ok ) throws Exception {
        final String path = "forester/demo/genome-regions.xml";
        final Phylogeny phy = FigureRenderer.readTrees( new java.io.File( System.getProperty( "user.dir" ), path ) )[ 0 ];
        final MainFrame[] mf = new MainFrame[ 1 ];
        SwingUtilities.invokeAndWait( () -> {
            mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] {}, new Configuration(), "name room genes" );
            AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { phy }, "name room genes", path,
                                           mf[ 0 ].getConfiguration(), mf[ 0 ].getMainPanel() );
        } );
        SwingUtilities.invokeAndWait( () -> {
            try {
                final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                setLayout( mf[ 0 ], tp, "root left" );
                mf[ 0 ].getMainPanel().getControlPanel().showWhole();
                if ( !tp.shows( DisplayOption.SHOW_GENES ) ) {
                    fail( ok, "genome regions: precondition: a tree of genomes opens with its gene track" );
                    return;
                }
                final Export e = export( tp, new ExportSizeSpec( ExportSizeSpec.Unit.MILLIMETERS, 85, 85, 300 ) );
                if ( e.name_box == null ) {
                    fail( ok, "genome regions: precondition: the tree name is drawn" );
                    return;
                }
                nameClear( ok, "genome regions at 85 x 85 mm", e );
            }
            catch ( final Throwable t ) {
                t.printStackTrace();
                ok[ 0 ] = TestFail.here();
            }
            finally {
                mf[ 0 ].dispose();
            }
        } );
    }

    private static void setLayout( final MainFrame mf, final TreePanel tp, final String layout ) {
        if ( layout.equals( "circular" ) ) {
            mf.typeChanged( mf._circular_type_cbmi );
        }
        else if ( layout.equals( "unrooted" ) ) {
            mf.typeChanged( mf._unrooted_type_cbmi );
        }
        else {
            mf.typeChanged( mf._rectangular_type_cbmi );
            tp.setTreeOrientation( layout.equals( "root at top" ) ? Options.TREE_ORIENTATION.ROOT_TOP
                    : layout.equals( "root at bottom" ) ? Options.TREE_ORIENTATION.ROOT_BOTTOM
                            : Options.TREE_ORIENTATION.ROOT_LEFT );
        }
    }

    private static final class Export {

        int           reserve;
        BufferedImage with;
        BufferedImage without;
        int[]         name_box; // {x0, y0, x1, y1} of the name's ink, or null when none is drawn
    }

    /** One fixed-size export laid out as the exporters lay it out, painted with the name and without it. */
    private static Export export( final TreePanel tp, final ExportSizeSpec spec ) {
        final int w = spec.layoutWidthPt();
        final int h = spec.layoutHeightPt();
        final Export e = new Export();
        final int[] token = tp.layoutForExportSize( w, h );
        try {
            e.reserve = tp.treeNameExportReserveForTest();
            e.with = AptxUtil.renderPhylogenyToImage( w, h, tp, tp.getOptions(), false, SCALE, false );
            tp.paintTreeNameForTest( false );
            try {
                e.without = AptxUtil.renderPhylogenyToImage( w, h, tp, tp.getOptions(), false, SCALE, false );
            }
            finally {
                tp.paintTreeNameForTest( true );
            }
        }
        finally {
            tp.restoreLayoutAfterExport( token );
        }
        e.name_box = diffBox( e.with, e.without );
        return e;
    }

    /** The name's ink box in a SCREEN paint (laid out for the panel, painted as the window paints it), or null. */
    private static int[] screenNameBox( final TreePanel tp, final int w, final int h ) {
        tp.setSize( w, h );
        tp.calcParametersForPainting( w, h );
        final BufferedImage with = screenPaint( tp, w, h );
        tp.paintTreeNameForTest( false );
        try {
            return diffBox( with, screenPaint( tp, w, h ) );
        }
        finally {
            tp.paintTreeNameForTest( true );
        }
    }

    private static BufferedImage screenPaint( final TreePanel tp, final int w, final int h ) {
        final BufferedImage img = new BufferedImage( w, h, BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = img.createGraphics();
        g.setColor( Color.WHITE );
        g.fillRect( 0, 0, w, h );
        tp.paintPhylogeny( g, false, false, 0, 0, 0, 0 );
        g.dispose();
        return img;
    }

    private static int[] diffBox( final BufferedImage a, final BufferedImage b ) {
        int x0 = Integer.MAX_VALUE, y0 = Integer.MAX_VALUE, x1 = -1, y1 = -1;
        for( int y = 0; y < a.getHeight(); ++y ) {
            for( int x = 0; x < a.getWidth(); ++x ) {
                if ( a.getRGB( x, y ) != b.getRGB( x, y ) ) {
                    x0 = Math.min( x0, x );
                    y0 = Math.min( y0, y );
                    x1 = Math.max( x1, x );
                    y1 = Math.max( y1, y );
                }
            }
        }
        return ( x1 < 0 ) ? null : new int[] { x0, y0, x1, y1 };
    }

    /** Clear by at least 2 pt above (image px at {@link #SCALE}): a name that merely touches the tree reads as part
     *  of it. */
    private static final int MIN_CLEAR_PX = (int) Math.round( 2 * SCALE );

    /** The name of export {@code e} prints over nothing (no ink under its box) and has the tree at least 2 pt above. */
    private static void nameClear( final boolean[] ok, final String where, final Export e ) {
        final int under = inkUnder( e.without, e.name_box );
        final int clear = clearanceAbove( e.without, e.name_box );
        if ( ( under > 0 ) || ( clear < MIN_CLEAR_PX ) ) {
            fail( ok, where + ": the tree name prints over or touches what is drawn (" + under + " px of ink under "
                    + box( e ) + ", " + clear + " px clear above, at least " + MIN_CLEAR_PX + " wanted)" );
        }
    }

    /** Rows (image px) from the top of box {@code b} up to the nearest ink in its columns; MAX_VALUE when none. */
    private static int clearanceAbove( final BufferedImage im, final int[] b ) {
        for( int y = b[ 1 ] - 1; y >= 0; --y ) {
            if ( inkUnder( im, new int[] { b[ 0 ] + 1, y + 1, b[ 2 ] - 1, y - 1 } ) > 0 ) {
                return b[ 1 ] - 1 - y;
            }
        }
        return Integer.MAX_VALUE;
    }

    /** Ink (a channel under 0xE8: the core, not the antialiased fringe) in the box grown by one pixel. */
    private static int inkUnder( final BufferedImage im, final int[] b ) {
        int n = 0;
        for( int y = Math.max( 0, b[ 1 ] - 1 ); y <= Math.min( im.getHeight() - 1, b[ 3 ] + 1 ); ++y ) {
            for( int x = Math.max( 0, b[ 0 ] - 1 ); x <= Math.min( im.getWidth() - 1, b[ 2 ] + 1 ); ++x ) {
                final int p = im.getRGB( x, y );
                if ( ( ( ( p >> 16 ) & 0xFF ) < 0xE8 ) || ( ( ( p >> 8 ) & 0xFF ) < 0xE8 ) || ( ( p & 0xFF ) < 0xE8 ) ) {
                    ++n;
                }
            }
        }
        return n;
    }

    private static String box( final Export e ) {
        final int[] b = e.name_box;
        return ( b == null ) ? "none" : ( "[" + b[ 0 ] + "," + b[ 1 ] + " - " + b[ 2 ] + "," + b[ 3 ] + "]" );
    }

    /**
     * A ladder ((((t1,t2),t3),t4)...,tN): the root's second child is the LAST tip, so the root's line and the last
     * tips' branches run along the bottom rows from the left edge -- where the name sits. Label lengths and branch
     * lengths vary, so no regular spacing decides the outcome.
     */
    private static Phylogeny ladder( final int n, final boolean aligned ) {
        PhylogenyNode cur = tip( 1, aligned );
        for( int i = 2; i <= n; ++i ) {
            final PhylogenyNode p = new PhylogenyNode();
            p.addAsChild( cur );
            p.addAsChild( tip( i, aligned ) );
            cur.setDistanceToParent( 0.02 + ( 0.01 * ( i % 3 ) ) );
            cur = p;
        }
        final Phylogeny phy = new Phylogeny();
        phy.setRoot( cur );
        phy.setRooted( true );
        phy.setName( NAME );
        phy.externalNodesHaveChanged();
        return phy;
    }

    private static PhylogenyNode tip( final int i, final boolean aligned ) {
        final PhylogenyNode t = new PhylogenyNode();
        t.setName( String.format( "Tip%02d", i ) + "_abcdefghij".substring( 0, 1 + ( ( i * 3 ) % 9 ) ) );
        t.setDistanceToParent( 0.1 + ( 0.07 * ( i % 5 ) ) );
        if ( aligned ) {
            final StringBuilder sb = new StringBuilder();
            for( int k = 0; k < 30; ++k ) {
                sb.append( "ACGT".charAt( ( ( i * 7 ) + ( k * 3 ) + ( ( i * k ) % 5 ) ) % 4 ) );
            }
            final Sequence s = new Sequence();
            s.setMolecularSequence( sb.toString() );
            s.setMolecularSequenceAligned( true );
            t.getNodeData().addSequence( s );
        }
        return t;
    }

    private static void fail( final boolean[] ok, final String message ) {
        System.out.println( "  [TreeNameRoomTest] " + message );
        ok[ 0 ] = false;
    }
}
