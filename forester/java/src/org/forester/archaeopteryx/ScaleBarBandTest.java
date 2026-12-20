// Tests for the scale bar's band under a root-left tree and its backing in the window.
//
// FORESTER -- software libraries and applications
// for evolutionary biology research and applications.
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
// Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

package org.forester.archaeopteryx;

import java.awt.Graphics2D;
import java.awt.GraphicsEnvironment;
import java.awt.Point;
import java.awt.Rectangle;
import java.awt.image.BufferedImage;
import java.io.File;

import javax.swing.JViewport;
import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;

/**
 * The scale bar in the window (Christian, 2026-12-20, as Archaeopteryx.js has it): held at the window's bottom left,
 * below the root. Under a ROOT-LEFT tree it has a band of its own below the last row, in the fit and in the scroll
 * extent, so the tree seen whole and the tree's bottom scrolled into view both end above the bar; showing or hiding
 * the bar fits the tree anew. In every layout the bar has the background's colour behind it in the window, so what is
 * scrolled under it does not show through: the bar's patch of the window is the same picture wherever the view is.
 * Deliberately not: a band in root top/bottom, circular or unrooted, a band for a cladogram (it has no bar), a
 * backing in a file. Headful; a green no-op when headless.
 */
public final class ScaleBarBandTest {

    private static final String DEMO = "forester/demo/bat-phylogeny.xml";
    private static MainFrame    mf;
    private static boolean      ok;

    public static void main( final String[] args ) {
        final boolean r = test();
        System.out.println( "ScaleBarBand: " + ( r ? "OK." : "FAILED." ) );
        System.exit( r ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        ok = true;
        mf = null;
        try {
            final Phylogeny phy = FigureRenderer.readTrees( new File( DEMO ) )[ 0 ];
            SwingUtilities.invokeAndWait( () -> {
                mf = MainFrameApplication.createInstance( new Phylogeny[] {}, new Configuration(), "scale bar band" );
                mf._window.setSize( 1000, 760 );
                AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { phy }, "t", "t", mf.getConfiguration(),
                                               mf.getMainPanel() );
            } );
            TestWindows.settle( mf._window, 1000, 760 );
            run();
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            ok = false;
        }
        finally {
            if ( mf != null ) {
                final MainFrame m = mf;
                SwingUtilities.invokeLater( () -> m._window.dispose() );
            }
        }
        return ok;
    }

    private static void run() throws Exception {
        final int[] last_row_without = new int[ 1 ];
        final int[] narrow = new int[ 1 ];
        // --- no bar asked for: no band, no backing ---------------------------------------------------------------
        edt( () -> {
            mf.getMainPanel().getControlPanel().getLayoutButton( LayoutIcon.Kind.ROOT_LEFT ).doClick();
            if ( mf._show_scale_cbmi.isSelected() ) {
                mf._show_scale_cbmi.doClick();
            }
            mf.showWhole();
        } );
        edt( () -> {
            final TreePanel tp = tp();
            paint( tp );
            check( tp.scaleBarBottomReserveForTest() == 0, "no bar asked for: no band, but " + tp.scaleBarBottomReserveForTest() );
            check( tp.scaleBarBackingForTest() == null, "no bar asked for: no backing" );
            last_row_without[ 0 ] = lowestNode( tp );
        } );
        // --- the bar switched on as the user does: the tree is fitted anew, above the bar -------------------------
        edt( () -> mf._show_scale_cbmi.doClick() );
        edt( () -> {
            final TreePanel tp = tp();
            paint( tp );
            final int ascent = tp.getFontMetrics( tp.getMainPanel().getTreeFontSet().getSmallFont() ).getAscent();
            check( tp.scaleBarBottomReserveForTest() == ( 21 + ascent ), "root left: the band is the bar's reach, 21 + "
                    + ascent + ", but " + tp.scaleBarBottomReserveForTest() );
            final Rectangle b = tp.scaleBarBackingForTest();
            check( b != null, "root left: the bar has a backing" );
            if ( b == null ) {
                return;
            }
            final Rectangle vr = tp.getVisibleRect();
            check( vr.contains( b ), "the backing " + b + " lies in the window " + vr );
            check( tp.getHeight() <= viewport().getHeight(), "switching the bar on fits the tree anew: the panel is "
                    + tp.getHeight() + " high in a window of " + viewport().getHeight() );
            check( last_row_without[ 0 ] >= b.y, "precondition: without the band the last row, at "
                    + last_row_without[ 0 ] + ", stood where the bar is, from " + b.y );
            check( lowestNode( tp ) < b.y, "seen whole, the last row (" + lowestNode( tp ) + ") ends above the bar (" + b.y + ")" );
            check( b.x <= tp.getPhylogeny().getRoot().getXcoord(), "the bar starts at or left of the root" );
            inkInsideBacking( tp, "" );
            narrow[ 0 ] = b.width;
        } );
        // a tree that states its unit has a label longer than its bar: the backing is behind the label too
        edt( () -> {
            tp().getPhylogeny().setDistanceUnit( "substitutions per site" );
            tp().calculateScaleDistance();
        } );
        edt( () -> {
            final TreePanel tp = tp();
            paint( tp );
            final Rectangle b = tp.scaleBarBackingForTest();
            check( ( b != null ) && ( b.width > ( narrow[ 0 ] + 60 ) ), "precondition: with a unit the label is longer than the bar: "
                    + b + " against a width of " + narrow[ 0 ] );
            inkInsideBacking( tp, "with a unit: " );
            tp.getPhylogeny().setDistanceUnit( "" );
            tp.calculateScaleDistance();
        } );
        // --- zoomed in, the view at the tree's bottom: the band is in the scroll extent ---------------------------
        zoom( 2 );
        edt( () -> scrollTo( 0, 1 ) );
        edt( () -> {
            final TreePanel tp = tp();
            paint( tp );
            final Rectangle b = tp.scaleBarBackingForTest();
            check( tp.getHeight() > viewport().getHeight(), "precondition: zoomed, the tree is taller than the window" );
            check( ( b != null ) && ( ( b.y + b.height ) <= tp.getHeight() ) && ( b.y > ( tp.getHeight() - 60 ) ),
                   "precondition: the view is at the tree's bottom, the bar " + b + " at the bottom of " + tp.getHeight() );
            check( ( b != null ) && ( lowestNode( tp ) < b.y ), "zoomed, at the tree's bottom, the last row ("
                    + lowestNode( tp ) + ") ends above the bar " + b );
        } );
        showsNothingThrough( "root left" );
        // --- switched off again: the band is given back ------------------------------------------------------------
        edt( () -> mf._show_scale_cbmi.doClick() );
        edt( () -> {
            final TreePanel tp = tp();
            paint( tp );
            check( tp.scaleBarBottomReserveForTest() == 0, "bar off again: no band" );
            check( tp.scaleBarBackingForTest() == null, "bar off again: no backing" );
            check( tp.getHeight() <= viewport().getHeight(), "switching the bar off fits the tree anew" );
            check( lowestNode( tp ) == last_row_without[ 0 ], "bar off again: the last row is back at " + last_row_without[ 0 ]
                    + ", not " + lowestNode( tp ) );
        } );
        edt( () -> mf._show_scale_cbmi.doClick() );
        // --- zoomed in, the switch keeps the zoom and the place; only the scroll extent follows ----------------------
        final float[] ydist = new float[ 1 ];
        final Point[] place = new Point[ 1 ];
        final int[] height = new int[ 2 ];
        zoom( 3 );
        edt( () -> scrollTo( 0.5, 0.5 ) );
        edt( () -> {
            ydist[ 0 ] = tp().getYdistance();
            place[ 0 ] = viewport().getViewPosition();
            height[ 0 ] = tp().getHeight();
            height[ 1 ] = tp().scaleBarBottomReserveForTest();
            check( ( place[ 0 ].y > 0 ) && ( height[ 1 ] > 0 ), "precondition: zoomed in, scrolled, the band there" );
        } );
        edt( () -> mf._show_scale_cbmi.doClick() );
        edt( () -> {
            check( tp().getYdistance() == ydist[ 0 ], "zoomed in, switching the bar off keeps the zoom" );
            check( viewport().getViewPosition().equals( place[ 0 ] ), "zoomed in, switching the bar off keeps the place "
                    + place[ 0 ] + ", not " + viewport().getViewPosition() );
            check( tp().getHeight() == ( height[ 0 ] - height[ 1 ] ), "zoomed in, the scroll extent gives the band back: "
                    + tp().getHeight() + " after " + height[ 0 ] + " with a band of " + height[ 1 ] );
        } );
        edt( () -> mf._show_scale_cbmi.doClick() );
        edt( () -> {
            check( tp().getYdistance() == ydist[ 0 ], "zoomed in, switching the bar on keeps the zoom" );
            check( viewport().getViewPosition().equals( place[ 0 ] ), "zoomed in, switching the bar on keeps the place" );
            check( tp().getHeight() == height[ 0 ], "zoomed in, the scroll extent takes the band: " + tp().getHeight()
                    + ", not " + height[ 0 ] );
        } );
        edt( () -> mf.showWhole() );
        // --- the switch is the window's: a tree seen whole in a tab BEHIND is fitted when that tab is next selected --
        final Phylogeny second = FigureRenderer.readTrees( new File( DEMO ) )[ 0 ];
        edt( () -> AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { second }, "second", "second", mf.getConfiguration(),
                                                  mf.getMainPanel() ) );
        edt( () -> {
            check( mf.getMainPanel().getCurrentTabIndex() == 1, "precondition: the second tab is in front" );
            check( tp().scaleBarBottomReserveForTest() > 0, "precondition: the second tab has the band" );
            mf._show_scale_cbmi.doClick();
        } );
        edt( () -> mf.getMainPanel().getTabbedPane().setSelectedIndex( 0 ) );
        edt( () -> {
            final TreePanel tp = tp();
            paint( tp );
            check( lowestNode( tp ) == last_row_without[ 0 ], "the bar switched off in another tab: the tab behind is "
                    + "fitted without the band when selected, its last row at " + last_row_without[ 0 ] + ", not "
                    + lowestNode( tp ) );
            check( tp.getHeight() <= viewport().getHeight(), "the tab behind is seen whole when selected" );
        } );
        // --- the band is a tab's own: a phylogram laid out BEHIND a cladogram keeps it ------------------------------
        edt( () -> mf._show_scale_cbmi.doClick() );
        edt( () -> mf.getMainPanel().getControlPanel().getDisplayAsCladogramRb().doClick() );
        edt( () -> {
            mf.getMainPanel().getControlPanel().showWholeAll();
            final TreePanel behind = mf.getMainPanel().getTreePanels().get( 1 );
            check( !mf.getMainPanel().getControlPanel().isDrawPhylogram(), "precondition: a cladogram is in front" );
            check( behind.scaleBarBottomReserveForTest() > 0, "a phylogram laid out behind a cladogram keeps its band" );
            check( tp().scaleBarBottomReserveForTest() == 0, "the cladogram in front has none" );
        } );
        edt( () -> mf.getMainPanel().getControlPanel().getDisplayAsUnalignedPhylogramRb().doClick() );
        // --- another program's way in (the alignment compactor's tree window): the bar on, the tree fitted -----------
        edt( () -> mf._show_scale_cbmi.doClick() );
        edt( () -> {
            mf.showWhole();
            check( !mf._show_scale_cbmi.isSelected() && ( tp().scaleBarBottomReserveForTest() == 0 ),
                   "precondition: the bar is off" );
        } );
        edt( () -> mf.applyTreeDisplayPreferences( null, 0, true ) );
        edt( () -> {
            final TreePanel tp = tp();
            paint( tp );
            final Rectangle b = tp.scaleBarBackingForTest();
            check( mf._show_scale_cbmi.isSelected(), "switched on from outside, the Scale box is ticked" );
            check( ( b != null ) && ( lowestNode( tp ) < b.y ), "switched on from outside, the tree is fitted above the bar: "
                    + lowestNode( tp ) + ", " + b );
            check( tp.getHeight() <= viewport().getHeight(), "switched on from outside, the tree is still seen whole" );
        } );
        // --- a tree seen whole has nothing scrolled under its bar: no backing is painted over it (root top) ---------
        final Phylogeny crowded = FigureRenderer.readTrees( new File( "forester/demo/radial-labels-crowded.xml" ) )[ 0 ];
        edt( () -> AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { crowded }, "crowded", "crowded", mf.getConfiguration(),
                                                  mf.getMainPanel() ) );
        edt( () -> {
            mf.getMainPanel().getControlPanel().getLayoutButton( LayoutIcon.Kind.ROOT_TOP ).doClick();
            mf.showWhole();
        } );
        final Rectangle[] under = new Rectangle[ 1 ];
        edt( () -> {
            final TreePanel tp = tp();
            final BufferedImage with = paint( tp );
            under[ 0 ] = tp.scaleBarBackingForTest();
            tp.setNoScaleBackingForTest( true );
            final BufferedImage without = paint( tp );
            tp.setNoScaleBackingForTest( false );
            check( tp.isVerticalOrientation() && ( under[ 0 ] != null ), "precondition: root top, the bar drawn" );
            check( java.util.Arrays.equals( with.getRGB( 0, 0, with.getWidth(), with.getHeight(), null, 0, with.getWidth() ),
                                            without.getRGB( 0, 0, with.getWidth(), with.getHeight(), null, 0, with.getWidth() ) ),
                   "seen whole, no backing is painted over the tree" );
            mf._show_scale_cbmi.doClick();
        } );
        edt( () -> {
            final TreePanel tp = tp();
            final BufferedImage i = paint( tp );
            final Rectangle b = under[ 0 ];
            final Rectangle vr = tp.getVisibleRect();
            int ink = 0;
            if ( b != null ) {
                final int bg = i.getRGB( 1, 1 );
                for( int x = b.x; x < ( b.x + b.width ); ++x ) {
                    for( int y = b.y; y < ( b.y + b.height ); ++y ) {
                        if ( i.getRGB( x - vr.x, y - vr.y ) != bg ) {
                            ++ink;
                        }
                    }
                }
            }
            check( ink > 0, "precondition: the tree stands where the bar is (the bar off, " + ink + " px of ink there)" );
            mf._show_scale_cbmi.doClick();
        } );
        // (a new tab opens in the layout chosen last: back to root left before the tabs below are added)
        edt( () -> mf.getMainPanel().getControlPanel().getLayoutButton( LayoutIcon.Kind.ROOT_LEFT ).doClick() );
        edt( () -> mf.getMainPanel().getTabbedPane().setSelectedIndex( 0 ) );
        edt( () -> mf.showWhole() );
        // --- a cladogram has no bar: no band, no backing ------------------------------------------------------------
        edt( () -> mf.getMainPanel().getControlPanel().getDisplayAsCladogramRb().doClick() );
        edt( () -> {
            final TreePanel tp = tp();
            paint( tp );
            check( tp.scaleBarBottomReserveForTest() == 0, "a cladogram: no band" );
            check( tp.scaleBarBackingForTest() == null, "a cladogram: no backing" );
        } );
        edt( () -> mf.getMainPanel().getControlPanel().getDisplayAsUnalignedPhylogramRb().doClick() );
        // --- a file: the band, no backing ---------------------------------------------------------------------------
        edt( () -> {
            final TreePanel tp = tp();
            mf.showWhole();
            final BufferedImage i = new BufferedImage( tp.getWidth(), tp.getHeight(), BufferedImage.TYPE_INT_RGB );
            final Graphics2D g = i.createGraphics();
            tp.paintPhylogeny( g, false, true, tp.getWidth(), tp.getHeight(), 0, 0 );
            g.dispose();
            check( tp.scaleBarBackingForTest() == null, "a file: the bar has no backing" );
            check( tp.scaleBarBottomReserveForTest() > 0, "a file: the band is kept" );
            paint( tp );
            check( tp.scaleBarBackingForTest() != null, "precondition: the window's paint of the same view has one" );
        } );
        // --- a time axis takes the bar's place: no band, no backing (new tabs; the Scale switch is the window's) ------
        for( final String demo : new String[] { "forester/demo/dinosaur-time-tree.xml",
                "forester/demo/sars-cov-2-time-tree.xml" } ) {
            final Phylogeny t = FigureRenderer.readTrees( new File( demo ) )[ 0 ];
            edt( () -> AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { t }, demo, demo, mf.getConfiguration(),
                                                      mf.getMainPanel() ) );
            edt( () -> {
                final TreePanel tp = tp();
                paint( tp );
                check( tp.getPhylogeny().getNumberOfExternalNodes() == t.getNumberOfExternalNodes(),
                       "precondition: the new tab is in front" );
                check( mf._show_scale_cbmi.isSelected() && tp.getOptions().isShowScale(), "precondition: Scale is on" );
                check( !tp.isRadialLayout() && !tp.isVerticalOrientation(), "precondition: " + demo + " opens root left" );
                check( tp.scaleBarBottomReserveForTest() == 0, demo + ": a time axis, no band, but "
                        + tp.scaleBarBottomReserveForTest() );
                check( tp.scaleBarBackingForTest() == null, demo + ": a time axis, no bar" );
            } );
        }
        // --- an alignment shown: the bar stands beside the alignment's bands, which are taller: no band of its own --
        final Phylogeny al = FigureRenderer.readTrees( new File( "forester/demo/alignment.xml" ) )[ 0 ];
        edt( () -> AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { al }, "al", "al", mf.getConfiguration(),
                                                  mf.getMainPanel() ) );
        final int[] band_before = new int[ 1 ];
        edt( () -> {
            mf.getMainPanel().getControlPanel().setCheckbox( DisplayOption.SHOW_MSA, false );
            mf.getMainPanel().getControlPanel().displayedPhylogenyMightHaveChanged( true );
            mf.showWhole();
        } );
        edt( () -> {
            check( !tp().shows( DisplayOption.SHOW_MSA ), "precondition: the alignment is not shown" );
            band_before[ 0 ] = tp().scaleBarBottomReserveForTest();
            mf.getMainPanel().getControlPanel().setCheckbox( DisplayOption.SHOW_MSA, true );
            mf.getMainPanel().getControlPanel().displayedPhylogenyMightHaveChanged( true );
            mf.showWhole();
        } );
        edt( () -> {
            final TreePanel tp = tp();
            paint( tp );
            final Rectangle b = tp.scaleBarBackingForTest();
            check( band_before[ 0 ] > 0, "precondition: without the alignment shown the bar has its band" );
            check( tp.shows( DisplayOption.SHOW_MSA ), "precondition: the alignment is shown" );
            check( tp.scaleBarBottomReserveForTest() == 0, "beside the alignment's bands the bar needs no band, but "
                    + tp.scaleBarBottomReserveForTest() );
            check( ( b != null ) && ( lowestNode( tp ) < b.y ), "with the alignment shown the last row ("
                    + lowestNode( tp ) + ") ends above the bar " + b );
        } );
        edt( () -> mf.getMainPanel().getTabbedPane().setSelectedIndex( 0 ) );
        // --- the other layouts: no band, a backing ------------------------------------------------------------------
        for( final LayoutIcon.Kind k : new LayoutIcon.Kind[] { LayoutIcon.Kind.ROOT_TOP, LayoutIcon.Kind.ROOT_BOTTOM,
                LayoutIcon.Kind.CIRCULAR, LayoutIcon.Kind.UNROOTED } ) {
            edt( () -> mf.getMainPanel().getControlPanel().getLayoutButton( k ).doClick() );
            edt( () -> {
                final TreePanel tp = tp();
                paint( tp );
                check( tp.scaleBarBottomReserveForTest() == 0, k + ": no band, but " + tp.scaleBarBottomReserveForTest() );
                final Rectangle b = tp.scaleBarBackingForTest();
                check( ( b != null ) && tp.getVisibleRect().contains( b ), k + ": the bar has a backing in the window, " + b );
            } );
            showsNothingThrough( k.toString() );
        }
    }

    /** The bar's own ink (line, ticks, label) lies inside its backing, a pixel to spare: seen whole, nothing else
     *  stands in the left half of the bar's rows. */
    private static void inkInsideBacking( final TreePanel tp, final String what ) {
        final BufferedImage i = paint( tp );
        final Rectangle b = tp.scaleBarBackingForTest();
        final Rectangle vr = tp.getVisibleRect();
        if ( b == null ) {
            check( false, what + "the bar has a backing" );
            return;
        }
        final int bg = i.getRGB( 1, 1 );
        int ink = 0;
        int outside = 0;
        for( int x = 0; x < ( vr.width / 2 ); ++x ) {
            for( int y = b.y - 6; y < vr.height; ++y ) {
                if ( i.getRGB( x, y ) != bg ) {
                    ++ink;
                    if ( ( x <= b.x ) || ( x >= ( ( b.x + b.width ) - 1 ) ) || ( y <= b.y )
                            || ( y >= ( ( b.y + b.height ) - 1 ) ) ) {
                        ++outside;
                    }
                }
            }
        }
        check( ink > 40, what + "precondition: the bar is drawn (" + ink + " px of ink)" );
        check( outside == 0, what + "the bar's ink lies inside its backing " + b + ", but " + outside + " px do not" );
    }

    /** Zoomed in, the bar's patch of the window is one picture wherever the view is; without the backing it is not. */
    private static void showsNothingThrough( final String what ) throws Exception {
        zoom( 4 );
        final int[][] with = new int[ 1 ][];
        final boolean[] same = { true };
        final boolean[] same_without = { true };
        final int[][] without = new int[ 1 ][];
        for( int ix = 0; ix <= 4; ++ix ) {
            for( int iy = 0; iy <= 4; ++iy ) {
                final double fx = ix / 4.0;
                final double fy = iy / 4.0;
                edt( () -> scrollTo( fx, fy ) );
                edt( () -> {
                    final TreePanel tp = tp();
                    final int[] a = patch( tp );
                    tp.setNoScaleBackingForTest( true );
                    final int[] b = patch( tp );
                    tp.setNoScaleBackingForTest( false );
                    if ( ( a == null ) || ( b == null ) ) {
                        check( false, what + ": zoomed, the bar is drawn at " + fx + ", " + fy );
                        return;
                    }
                    if ( with[ 0 ] == null ) {
                        with[ 0 ] = a;
                        without[ 0 ] = b;
                    }
                    same[ 0 ] &= java.util.Arrays.equals( with[ 0 ], a );
                    same_without[ 0 ] &= java.util.Arrays.equals( without[ 0 ], b );
                } );
            }
        }
        check( !same_without[ 0 ], what + ": precondition: without the backing the tree shows through the bar somewhere" );
        check( same[ 0 ], what + ": with the backing the bar's patch is one picture wherever the view is" );
        edt( () -> mf.showWhole() );
    }

    /** The pixels of the bar's backing (placed relative to the window, with its place), as the screen paint draws them. */
    private static int[] patch( final TreePanel tp ) {
        final BufferedImage i = paint( tp );
        final Rectangle b = tp.scaleBarBackingForTest();
        if ( b == null ) {
            return null;
        }
        final Rectangle vr = tp.getVisibleRect();
        final int[] p = new int[ ( b.width * b.height ) + 4 ];
        i.getRGB( b.x - vr.x, b.y - vr.y, b.width, b.height, p, 4, b.width );
        p[ 0 ] = b.x - vr.x;
        p[ 1 ] = b.y - vr.y;
        p[ 2 ] = b.width;
        p[ 3 ] = b.height;
        return p;
    }

    private static BufferedImage paint( final TreePanel tp ) {
        final Rectangle vr = tp.getVisibleRect();
        final BufferedImage i = new BufferedImage( vr.width, vr.height, BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = i.createGraphics();
        g.translate( -vr.x, -vr.y );
        g.setClip( vr );
        tp.paintComponent( g );
        g.dispose();
        return i;
    }

    private static int lowestNode( final TreePanel tp ) {
        float y = 0;
        for( final PhylogenyNodeIterator it = tp.getPhylogeny().iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            y = Math.max( y, n.getYcoord() );
        }
        return (int) Math.ceil( y );
    }

    private static void zoom( final int steps ) throws Exception {
        edt( () -> {
            final ControlPanel cp = mf.getMainPanel().getControlPanel();
            for( int i = 0; i < steps; ++i ) {
                cp.zoomStep( () -> {
                    cp.zoomInY( 1.25f );
                    cp.zoomInX( 1.25f, 1.25f );
                } );
            }
        } );
    }

    private static void scrollTo( final double fx, final double fy ) {
        final TreePanel tp = tp();
        final JViewport v = viewport();
        v.setViewPosition( new Point( (int) ( fx * Math.max( 0, tp.getWidth() - v.getWidth() ) ),
                                      (int) ( fy * Math.max( 0, tp.getHeight() - v.getHeight() ) ) ) );
    }

    private static JViewport viewport() {
        return mf.getMainPanel().getCurrentScrollPane().getViewport();
    }

    private static TreePanel tp() {
        return mf.getMainPanel().getCurrentTreePanel();
    }

    /** One step on the event thread, then time for the window to follow (a zoom's new size, a scroll). */
    private static void edt( final Runnable r ) throws Exception {
        SwingUtilities.invokeAndWait( r );
        Thread.sleep( 60 );
        SwingUtilities.invokeAndWait( () -> mf._window.validate() );
    }

    private static void check( final boolean cond, final String msg ) {
        if ( !cond ) {
            ok = false;
            System.out.println( "ScaleBarBandTest FAILED: " + msg );
        }
    }
}
