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
import java.awt.Point;
import java.awt.Rectangle;
import java.awt.event.MouseEvent;
import java.awt.image.BufferedImage;
import java.io.File;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

import javax.swing.SwingUtilities;

import org.forester.archaeopteryx.Options.PHYLOGENY_GRAPHICS_TYPE;
import org.forester.archaeopteryx.Options.TREE_ORIENTATION;
import org.forester.archaeopteryx.TreePanel.CLADE_VIS;
import org.forester.archaeopteryx.TreePanel.CladeMarkHit;
import org.forester.phylogeny.Phylogeny;

/**
 * The names of clade marks (Christian, 2026-12-16, for both programs): two points larger than the tip labels, never
 * under 11 in the window (on a fixed-size page without that minimum), drawn only where the clade has room at that
 * size, and, around a circle, only where it does not run off the canvas; a clade left without its name says it on its mark's hover card. On the crowded clade-box demo -- seven large
 * genera, six of a single tip -- as bars, brackets and shaded boxes in all five layouts. Guarded to a no-op on a
 * headless box.
 */
public final class CladeNameSizeTest {

    private static final String      DEMO    = "forester/demo/clade-boxes-crowded.xml";
    private static final Set<String> ONE_TIP = new HashSet<>( Arrays.asList( "Hepatovirus", "Parechovirus", "Cardiovirus",
                                                                             "Senecavirus", "Tremovirus", "Cosavirus" ) );
    private static final Set<String> LARGE   = new HashSet<>( Arrays.asList( "Enterovirus", "Kobuvirus", "Aphthovirus",
                                                                             "Sapelovirus", "Teschovirus",
                                                                             "Avihepatovirus", "Salivirus" ) );
    private static final String[]    LAYOUTS = { "left", "top", "bottom", "circular", "unrooted" };
    private static boolean           _ok;
    private static int               _judged; // one-tip marks in the open, pointed at

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "CladeNameSize: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        _ok = true;
        _judged = 0;
        sizes();
        if ( GraphicsEnvironment.isHeadless() ) {
            return _ok;
        }
        try {
            final Phylogeny phy = FigureRenderer.readTrees( new File( System.getProperty( "user.dir" ), DEMO ) )[ 0 ];
            final MainFrame[] mf = new MainFrame[ 1 ];
            SwingUtilities.invokeAndWait( () -> mf[ 0 ] = MainFrameApplication
                    .createInstance( new Phylogeny[] { phy }, new Configuration(), "clade names" ) );
            try {
                TestWindows.settle( mf[ 0 ]._window, 820, 700 ); // a circle of this size gives one tip under 14 px
                SwingUtilities.invokeAndWait( () -> {
                    for( final CLADE_VIS style : CLADE_VIS.values() ) {
                        for( final String layout : LAYOUTS ) {
                            inLayout( mf[ 0 ], style, layout );
                        }
                    }
                    check( _judged >= 60, "precondition: of 90 one-tip marks most lie in the open, got " + _judged );
                    followsTheLabels( mf[ 0 ] );
                    onAPage( mf[ 0 ] );
                    wideEnough( mf[ 0 ] );
                } );
            }
            finally {
                SwingUtilities.invokeAndWait( () -> mf[ 0 ].dispose() );
            }
        }
        catch ( final Throwable t ) {
            t.printStackTrace();
            return false;
        }
        return _ok;
    }

    private static void sizes() {
        check( TreePanel.cladeNameSize( 12, false ) == 14, "labels of 12: names of 14" );
        check( TreePanel.cladeNameSize( 9, false ) == 11, "labels of 9: names of 11" );
        check( TreePanel.cladeNameSize( 4, false ) == 11, "labels of 4: names of 11, the smallest in the window" );
        check( TreePanel.cladeNameSize( 6, true ) == 8, "labels of 6 on a fixed-size page: names of 8" );
        check( TreePanel.cladeNameSize( 12, true ) == 14, "labels of 12 on a fixed-size page: names of 14" );
    }

    private static void inLayout( final MainFrame mf, final CLADE_VIS style, final String layout ) {
        final TreePanel tp = mf.getCurrentTreePanel();
        final String at = style + ", " + layout + ": ";
        marks( mf, style, layout );
        final List<String> none = tp.cladeNamesWithoutRoomForTest();
        // upright and side by side at root top / bottom, a box's name needs its whole width
        final boolean box_across = ( style == CLADE_VIS.BOXES ) && ( layout.equals( "top" ) || layout.equals( "bottom" ) );
        check( box_across ? none.containsAll( ONE_TIP ) : new HashSet<>( none ).equals( ONE_TIP ),
               at + "the one-tip genera, and only they, have no room; got " + none );
        // a name with room can still give way to a larger clade's (NamesGiveWayTest): what is drawn had room
        final Set<String> drawn = new HashSet<>( tp.cladeBoxNamesDrawnForTest() );
        drawn.addAll( tp.cladeColumnNamesDrawnForTest().keySet() );
        check( !drawn.isEmpty() && LARGE.containsAll( drawn ), at + "only names with room are drawn; got " + drawn );
        final List<String> cut = tp.cladeNamesCutForTest();
        check( LARGE.containsAll( cut ) && java.util.Collections.disjoint( cut, drawn ), at + "cut or drawn, never both: "
                + cut );
        check( layout.equals( "circular" ) || cut.isEmpty(), at + "names are cut around a circle only: " + cut );
        drawn.addAll( cut );
        if ( !box_across && !layout.equals( "top" ) && !layout.equals( "bottom" ) && !layout.equals( "left" ) ) {
            check( drawn.equals( LARGE ), at + "every large genus is named, or would be cut; got " + drawn );
        }
        drawn.removeAll( cut );
        onCanvas( tp, at, tp.getWidth(), tp.getHeight() );
        if ( layout.equals( "circular" ) && ( style != CLADE_VIS.BOXES ) ) {
            check( !cut.isEmpty(), at + "precondition: in a window this narrow some names would be cut" );
        }
        for( final Float size : tp.cladeColumnNamesDrawnForTest().values() ) {
            check( size == ( tp.labelFontSizeForTest() + 2 ), at + "a name of " + size + " beside labels of "
                    + tp.labelFontSizeForTest() );
        }
        // what the pointer finds: every bar and bracket, but a box only when its name is left out
        final Set<String> found = new HashSet<>();
        for( final CladeMarkHit h : tp.cladeMarkHitsForTest() ) {
            found.add( h.band.getTaxon() );
        }
        final Set<String> all = new HashSet<>( LARGE );
        all.addAll( ONE_TIP );
        if ( style == CLADE_VIS.BOXES ) {
            all.removeAll( drawn );
        }
        check( found.equals( all ), at + "the marks the pointer finds: " + found + ", not " + all );
        // where the pointer finds a mark, the mark is: its colour is on the panel there, in every layout's frame
        final BufferedImage img = render( tp );
        for( final CladeMarkHit h : tp.cladeMarkHitsForTest() ) {
            if ( !ONE_TIP.contains( h.band.getTaxon() ) ) {
                continue;
            }
            final Point p = inside( h );
            if ( p == null ) {
                fail( at + h.band.getTaxon() + "'s mark has no pixel" );
                continue;
            }
            if ( tp.isOnAnyLegend( new MouseEvent( tp, MouseEvent.MOUSE_MOVED, 0, 0, p.x, p.y, 0, false ) ) ) {
                continue; // under the legend, which answers the pointer itself (MouseListener)
            }
            ++_judged;
            if ( style == CLADE_VIS.BARS ) {
                boolean seen = false; // a one-tip bar is a few pixels: its edges are antialiased
                for( int dx = -1; dx <= 1; ++dx ) {
                    for( int dy = -1; dy <= 1; ++dy ) {
                        seen |= ( p.x + dx >= 0 ) && ( p.x + dx < img.getWidth() ) && ( p.y + dy >= 0 )
                                && ( p.y + dy < img.getHeight() )
                                && near( new Color( img.getRGB( p.x + dx, p.y + dy ) ), h.band.getColor() );
                    }
                }
                check( seen, at + h.band.getTaxon() + ": the bar is where the pointer finds it, at " + p );
            }
            if ( tp.findNode( p.x, p.y ) != null ) {
                continue; // a node is found first
            }
            check( tp.cladeMarkAt( p.x, p.y ) != null, at + h.band.getTaxon() + " is found under the pointer" );
            move( tp, p );
            check( ( tp.hoverCardMarkForTest() != null )
                    && ( tp.hoverCardMarkForTest().band == tp.cladeMarkAt( p.x, p.y ).band ), at + "the card names "
                            + h.band.getTaxon() );
        }
        move( tp, new Point( 1, 1 ) );
        check( tp.hoverCardMarkForTest() == null, at + "away from the marks the card is gone" );
        // an export drawn in between changes nothing the pointer finds
        final List<CladeMarkHit> before = new java.util.ArrayList<>( tp.cladeMarkHitsForTest() );
        export( tp, () -> {} );
        check( before.equals( tp.cladeMarkHitsForTest() ), at + "an export leaves the marks the pointer finds alone" );
    }

    /** Tiny labels: names of 11; large ones: names two points larger, and the room asked for grows with them. */
    private static void followsTheLabels( final MainFrame mf ) {
        final TreePanel tp = mf.getCurrentTreePanel();
        final TreeFontSet fonts = mf.getMainPanel().getTreeFontSet();
        final int user = fonts.getUserFontSize();
        try {
            for( final int[] c : new int[][] { { 4, 11 }, { 20, 22 } } ) {
                fonts.setUserFontSize( c[ 0 ] );
                marks( mf, CLADE_VIS.BARS, "circular" );
                check( tp.labelFontSizeForTest() == c[ 0 ], "precondition: labels of " + c[ 0 ] + ", got "
                        + tp.labelFontSizeForTest() );
                check( !tp.cladeColumnNamesDrawnForTest().isEmpty(), "labels of " + c[ 0 ] + ": names drawn" );
                for( final Float size : tp.cladeColumnNamesDrawnForTest().values() ) {
                    check( size == c[ 1 ], "labels of " + c[ 0 ] + ": names of " + c[ 1 ] + ", got " + size );
                }
            }
        }
        finally {
            fonts.setUserFontSize( user );
        }
        // the edge, rectangular: a one-tip bar is one row tall, so the six names come back as the rows pass the size
        marks( mf, CLADE_VIS.BARS, "left" );
        for( final int[] c : new int[][] { { 13, 0 }, { 15, 1 } } ) { // a row's height; whether it has room for a 14 pt name
            tp.calcParametersForPainting( tp.getWidth(), 150 * c[ 0 ] );
            final int wanted = 150 * c[ 0 ];
            int h = wanted;
            while( ( 2 * tp.getYdistance() ) < ( c[ 0 ] - 0.2 ) ) { // the margins take a little
                h += 10;
                tp.calcParametersForPainting( tp.getWidth(), h );
            }
            final BufferedImage img = new BufferedImage( tp.getWidth(), h, BufferedImage.TYPE_INT_RGB );
            final Graphics2D g = img.createGraphics();
            tp.paintPhylogeny( g, false, true, tp.getWidth(), h, 0, 0 );
            g.dispose();
            check( Math.abs( ( 2 * tp.getYdistance() ) - c[ 0 ] ) < 0.5, "precondition: rows of " + c[ 0 ] + " px, got "
                    + ( 2 * tp.getYdistance() ) );
            check( tp.labelFontSizeForTest() == 12, "precondition: labels of 12, got " + tp.labelFontSizeForTest() );
            final boolean room = !tp.cladeNamesWithoutRoomForTest().contains( "Cosavirus" );
            check( room == ( c[ 1 ] == 1 ), "rows of " + c[ 0 ] + " px: a one-tip genus has "
                    + ( c[ 1 ] == 1 ? "" : "no " ) + "room for a name of 14; without room: "
                    + tp.cladeNamesWithoutRoomForTest() );
        }
        mf.showWhole();
    }

    private static void onAPage( final MainFrame mf ) {
        final TreePanel tp = mf.getCurrentTreePanel();
        marks( mf, CLADE_VIS.BARS, "circular" );
        final int[] tip = new int[ 1 ];
        export( tp, () -> {
            tip[ 0 ] = tp.labelFontSizeForTest();
            check( tp.cladeNameSize() == ( tip[ 0 ] + 2 ), "85 mm: names two points over labels of " + tip[ 0 ] + ", got "
                    + tp.cladeNameSize() );
            check( !tp.cladeColumnNamesDrawnForTest().isEmpty(), "85 mm: names drawn" );
            final ExportSizeSpec page = new ExportSizeSpec( ExportSizeSpec.Unit.MILLIMETERS, 85, 85, 300 );
            onCanvas( tp, "85 mm: ", page.layoutWidthPt(), page.layoutHeightPt() );
            check( !tp.cladeNamesCutForTest().isEmpty(), "85 mm: precondition: some names would be cut" );
            for( final Float size : tp.cladeColumnNamesDrawnForTest().values() ) {
                check( size == ( tip[ 0 ] + 2 ), "85 mm: a drawn name of " + size + " beside labels of " + tip[ 0 ] );
            }
        } );
        check( tip[ 0 ] < 9, "precondition: labels under 9 on an 85 mm page, or the minimum would not show; got "
                + tip[ 0 ] );
        check( tp.cladeNameSize() == 14, "back in the window: names of 14, got " + tp.cladeNameSize() );
    }

    /** No circular name of a bar or bracket reaches past a canvas of this size. */
    private static void onCanvas( final TreePanel tp, final String at, final int w, final int h ) {
        for( final java.awt.Shape s : tp.cladeColumnNameShapesForTest() ) {
            check( ( s.getBounds2D().getMinX() >= 0 ) && ( s.getBounds2D().getMinY() >= 0 )
                    && ( s.getBounds2D().getMaxX() <= w ) && ( s.getBounds2D().getMaxY() <= h ), at + "a name runs off the "
                            + w + " x " + h + " canvas: " + s.getBounds2D() );
        }
    }

    /** A circular window wide enough for every name cuts none. */
    private static void wideEnough( final MainFrame mf ) {
        final TreePanel tp = mf.getCurrentTreePanel();
        marks( mf, CLADE_VIS.BARS, "circular" );
        final int w = 1400; // the ring is as wide as the page is high: 400 px free on either side
        final int h = 600;
        final int[] token = tp.layoutForExportSize( w, h );
        try {
            AptxUtil.renderPhylogenyToImage( w, h, tp, tp.getOptions(), false, 1.0, false );
            for( final String taxon : tp.cladeNamesCutForTest() ) {
                // left and right there is room: only a name near the top or the bottom can be cut
                check( !taxon.equals( "Teschovirus" ) && !taxon.equals( "Kobuvirus" ), "1400 x 600: " + taxon
                        + " has room beside the ring" );
            }
            check( tp.cladeColumnNamesDrawnForTest().containsKey( "Teschovirus" ), "1400 x 600: Teschovirus is named" );
        }
        finally {
            tp.restoreLayoutAfterExport( token );
        }
    }

    // ---- helpers ------------------------------------------------------------------------------------------------

    private static void marks( final MainFrame mf, final CLADE_VIS style, final String layout ) {
        final TreePanel tp = mf.getCurrentTreePanel();
        tp.setPhylogenyGraphicsType( layout.equals( "circular" ) ? PHYLOGENY_GRAPHICS_TYPE.CIRCULAR
                : layout.equals( "unrooted" ) ? PHYLOGENY_GRAPHICS_TYPE.UNROOTED : PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
        tp.setTreeOrientation( layout.equals( "top" ) ? TREE_ORIENTATION.ROOT_TOP
                : layout.equals( "bottom" ) ? TREE_ORIENTATION.ROOT_BOTTOM : TREE_ORIENTATION.ROOT_LEFT );
        tp.setCladeBoxLabels( true );
        tp.setCladeLevels( Arrays.asList( new CladeLevel.Spec( "genus", TreePanel.CLADE_LABEL_ANGLE.VERTICAL, style ) ),
                           style, false, TaxonSource.TREE );
        mf.showWhole();
        tp.paintImmediately( 0, 0, tp.getWidth(), tp.getHeight() );
        tp.paintImmediately( 0, 0, tp.getWidth(), tp.getHeight() );
    }

    /** An 85 x 85 mm page; {@code look} while it is laid out, just painted. */
    private static void export( final TreePanel tp, final Runnable look ) {
        final ExportSizeSpec spec = new ExportSizeSpec( ExportSizeSpec.Unit.MILLIMETERS, 85, 85, 300 );
        final int[] token = tp.layoutForExportSize( spec.layoutWidthPt(), spec.layoutHeightPt() );
        try {
            AptxUtil.renderPhylogenyToImage( spec.layoutWidthPt(), spec.layoutHeightPt(), tp, tp.getOptions(), false, 1.0,
                                             false );
            look.run();
        }
        finally {
            tp.restoreLayoutAfterExport( token );
        }
    }

    /** A pixel whose whole square lies in the mark, the nearest to its middle; else any point it contains. */
    private static Point inside( final CladeMarkHit h ) {
        final Rectangle b = h.shape.getBounds();
        Point best = null;
        boolean whole = false;
        double d = Double.MAX_VALUE;
        for( int y = b.y; y <= ( b.y + b.height ); ++y ) {
            for( int x = b.x; x <= ( b.x + b.width ); ++x ) {
                if ( !h.shape.contains( x, y ) ) {
                    continue;
                }
                final boolean w = h.shape.contains( x, y, 1, 1 );
                final double e = Point.distance( x, y, b.getCenterX(), b.getCenterY() );
                if ( ( w && !whole ) || ( ( w == whole ) && ( e < d ) ) ) {
                    best = new Point( x, y );
                    whole = w;
                    d = e;
                }
            }
        }
        return best;
    }

    private static void move( final TreePanel tp, final Point p ) {
        tp.mouseMoved( new MouseEvent( tp, MouseEvent.MOUSE_MOVED, System.currentTimeMillis(), 0, p.x, p.y, 0, false ) );
    }

    private static BufferedImage render( final TreePanel tp ) {
        final BufferedImage img = new BufferedImage( tp.getWidth(), tp.getHeight(), BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = img.createGraphics();
        tp.printAll( g );
        g.dispose();
        return img;
    }

    private static boolean near( final Color a, final Color b ) {
        return ( Math.abs( a.getRed() - b.getRed() ) + Math.abs( a.getGreen() - b.getGreen() )
                + Math.abs( a.getBlue() - b.getBlue() ) ) < 60;
    }

    private static void check( final boolean b, final String what ) {
        if ( !b ) {
            fail( what );
        }
    }

    private static void fail( final String what ) {
        System.out.println( "  CladeNameSizeTest: " + what );
        _ok = false;
    }
}
