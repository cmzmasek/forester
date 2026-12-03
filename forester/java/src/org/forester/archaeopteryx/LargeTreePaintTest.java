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

import java.awt.Graphics2D;
import java.awt.GraphicsEnvironment;
import java.awt.Rectangle;
import java.awt.image.BufferedImage;
import java.util.ArrayList;
import java.util.List;

import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.Confidence;

/**
 * The rectangular paint's shortcuts for large trees change NOTHING that is drawn (2,048 tips with support values,
 * zoomed in so the viewport shows a small part):
 * <ul>
 * <li>a paint that culls against the viewport (support values off screen are claimed but not drawn; the viewport is
 * looked up once) equals, pixel for pixel, the paint that culls nothing -- at the top, in the middle and at the
 * bottom of the tree -- and decides the same numbers drawn and dropped wherever the view is;</li>
 * <li>the shortcut is taken: a zoomed-in paint draws a small part of the support values, not all;</li>
 * <li>the remembered support labels: a repaint builds none anew, and they follow what they are made from -- a support
 * value edited, the minimum confidence shown -- so the paint equals one that remembers nothing.</li>
 * </ul>
 * Headful; a green no-op when headless.
 */
public final class LargeTreePaintTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "LargeTreePaint: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        final boolean[] ok = { true };
        try {
            final Phylogeny phy = tree( 11 ); // 2^11 tips
            final MainFrame[] mf = new MainFrame[ 1 ];
            SwingUtilities.invokeAndWait( () -> {
                mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration(), "large" );
                mf[ 0 ]._window.setSize( 1000, 700 );
                mf[ 0 ]._window.validate();
            } );
            Thread.sleep( 500 ); // the window's own first layout
            SwingUtilities.invokeAndWait( () -> {
                try {
                    final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                    final ControlPanel cp = tp.getControlPanel();
                    tp.setPhylogenyGraphicsType( Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
                    cp.setCheckbox( DisplayOption.WRITE_CONFIDENCE_VALUES, true );
                    tp.getOptions().setShowOverview( false );
                    tp.setOvOn( false );
                    mf[ 0 ].showWhole();
                    int guard = 0;
                    while ( ( tp.getYdistance() < 8 ) && ( guard++ < 40 ) ) {
                        cp.zoomInY( 1.5f );
                    }
                    mf[ 0 ]._window.validate();
                    final int internal = phy.getNodeCount() - phy.getNumberOfExternalNodes() - 1; // the root has none
                    if ( !check( tp.getHeight() > ( 5 * tp.getVisibleRect().height ), "precondition: zoomed in, the panel ("
                            + tp.getHeight() + " px) is several viewports tall (" + tp.getVisibleRect().height + ")" ) ) {
                        ok[ 0 ] = false;
                        return;
                    }
                    // (1) culled == unculled, pixel for pixel, at three places; the same numbers drawn and dropped
                    int drawn0 = -1, dropped0 = -1;
                    for( final double at : new double[] { 0.0, 0.5, 1.0 } ) {
                        scrollTo( mf[ 0 ], tp, at );
                        tp.setNoViewCullForTest( true );
                        final BufferedImage reference = paint( tp );
                        final int all_drawn = tp.supportLabelWorkForTest()[ 0 ];
                        tp.setNoViewCullForTest( false );
                        final BufferedImage culled = paint( tp );
                        final int drawn = tp.supportLabelWorkForTest()[ 0 ];
                        ok[ 0 ] &= check( ink( reference ) > 500, "precondition: the view at " + at + " shows a tree ("
                                + ink( reference ) + " inked px)" );
                        ok[ 0 ] &= check( same( reference, culled ), "at " + at + " of the tree, the paint that culls "
                                + "against the viewport must equal the one that culls nothing (" + differing( reference, culled )
                                + " px differ)" );
                        ok[ 0 ] &= check( ( drawn > 0 ) && ( ( drawn * 5 ) < all_drawn ), "at " + at + ": a zoomed-in paint "
                                + "draws the support values in view, a small part of all: drew " + drawn + " of " + all_drawn );
                        if ( drawn0 < 0 ) {
                            drawn0 = tp.numbersDrawnForTest();
                            dropped0 = tp.numbersSuppressedForTest();
                            // (values under the default minimum confidence shown, 50, are not offered)
                            ok[ 0 ] &= check( ( ( drawn0 + dropped0 ) * 2 ) > internal, "precondition: most internal branches "
                                    + "offer their support value: " + ( drawn0 + dropped0 ) + " of " + internal );
                        }
                        else {
                            ok[ 0 ] &= check( ( tp.numbersDrawnForTest() == drawn0 ) && ( tp.numbersSuppressedForTest() == dropped0 ),
                                              "which numbers are drawn must not depend on where the view is: " + drawn0 + "/"
                                                      + dropped0 + " at the top, " + tp.numbersDrawnForTest() + "/"
                                                      + tp.numbersSuppressedForTest() + " at " + at );
                        }
                    }
                    // (2) the remembered labels
                    scrollTo( mf[ 0 ], tp, 0.0 );
                    tp.setNodeInPreorderToNull(); // forget
                    final BufferedImage first = paint( tp );
                    ok[ 0 ] &= check( tp.supportLabelWorkForTest()[ 1 ] == internal, "precondition: the first paint builds "
                            + "every support label: " + tp.supportLabelWorkForTest()[ 1 ] + " of " + internal );
                    final BufferedImage before = paint( tp );
                    ok[ 0 ] &= check( tp.supportLabelWorkForTest()[ 1 ] == 0, "a repaint builds no support label anew, built "
                            + tp.supportLabelWorkForTest()[ 1 ] );
                    ok[ 0 ] &= check( same( first, before ), "a repaint from the remembered labels must equal the paint that "
                            + "built them (" + differing( first, before ) + " px differ)" );
                    // an edited support value, on a branch in view
                    final PhylogenyNode shown = firstInternalInView( tp );
                    if ( !check( shown != null, "precondition: an internal node in view" ) ) {
                        ok[ 0 ] = false;
                        return;
                    }
                    shown.getBranchData().getConfidence( 0 ).setValue( 11.11 );
                    tp.setEdited( true );
                    final BufferedImage edited = paint( tp );
                    tp.setNodeInPreorderToNull(); // a paint that remembers nothing
                    final BufferedImage edited_fresh = paint( tp );
                    ok[ 0 ] &= check( !same( before, edited ), "precondition: the edited support value changes the picture" );
                    ok[ 0 ] &= check( same( edited, edited_fresh ), "after a support value was edited the paint must equal "
                            + "one that remembers nothing (" + differing( edited, edited_fresh ) + " px differ)" );
                    // an option the labels are made from: the minimum confidence shown
                    tp.getOptions().setMinConfidenceFraction( 0.8 );
                    final BufferedImage fewer = paint( tp );
                    tp.setNodeInPreorderToNull();
                    final BufferedImage fewer_fresh = paint( tp );
                    ok[ 0 ] &= check( !same( edited_fresh, fewer ), "precondition: a minimum confidence shown of 0.8 changes "
                            + "the picture" );
                    ok[ 0 ] &= check( same( fewer, fewer_fresh ), "after the minimum confidence shown changed the paint must "
                            + "equal one that remembers nothing (" + differing( fewer, fewer_fresh ) + " px differ)" );
                }
                finally {
                    mf[ 0 ].dispose();
                }
            } );
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return check( false, "unexpected " + e );
        }
        return ok[ 0 ];
    }

    /** A balanced tree of 2^depth tips, varied branch lengths, a support value with one decimal on every internal
     *  branch (the root's has none). */
    private static Phylogeny tree( final int depth ) {
        final int[] counter = { 0 };
        final PhylogenyNode root = grow( depth, counter );
        final Phylogeny phy = new Phylogeny();
        phy.setRoot( root );
        phy.setRooted( true );
        phy.externalNodesHaveChanged();
        return phy;
    }

    private static PhylogenyNode grow( final int depth, final int[] counter ) {
        final PhylogenyNode n = new PhylogenyNode();
        final int k = counter[ 0 ]++;
        n.setDistanceToParent( 0.02 + ( ( k % 7 ) * 0.013 ) );
        if ( depth == 0 ) {
            n.setName( "tip_" + k );
            return n;
        }
        n.addAsChild( grow( depth - 1, counter ) );
        n.addAsChild( grow( depth - 1, counter ) );
        n.getBranchData().addConfidence( new Confidence( 40.5 + ( k % 60 ), "bootstrap" ) );
        return n;
    }

    private static void scrollTo( final MainFrame mf, final TreePanel tp, final double fraction ) {
        final Rectangle vr = tp.getVisibleRect();
        final int y = (int) Math.round( fraction * ( tp.getHeight() - vr.height ) );
        tp.scrollRectToVisible( new Rectangle( 0, y, vr.width, vr.height ) );
        mf._window.validate();
    }

    /** What paintComponent paints: the viewport, clipped to it. */
    private static BufferedImage paint( final TreePanel tp ) {
        final Rectangle vr = tp.getVisibleRect();
        final BufferedImage img = new BufferedImage( vr.width, vr.height, BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = img.createGraphics();
        g.translate( -vr.x, -vr.y );
        g.setClip( vr );
        tp.paintPhylogeny( g, false, false, 0, 0, 0, 0 );
        g.dispose();
        return img;
    }

    private static PhylogenyNode firstInternalInView( final TreePanel tp ) {
        final Rectangle vr = tp.getVisibleRect();
        final List<PhylogenyNode> candidates = new ArrayList<>();
        for( final PhylogenyNode n : tp.paintOrderForTest() ) {
            if ( !n.isExternal() && !n.isRoot() && ( n.getYcoord() > ( vr.y + 40 ) ) && ( n.getYcoord() < ( vr.y + vr.height - 40 ) )
                    && ( n.getXcoord() > ( vr.x + 60 ) ) && ( n.getXcoord() < ( vr.x + vr.width - 60 ) )
                    && ( n.getNumberOfExternalNodes() == 2 ) ) {
                candidates.add( n );
            }
        }
        return candidates.isEmpty() ? null : candidates.get( 0 );
    }

    private static boolean same( final BufferedImage a, final BufferedImage b ) {
        return differing( a, b ) == 0;
    }

    private static int differing( final BufferedImage a, final BufferedImage b ) {
        if ( ( a.getWidth() != b.getWidth() ) || ( a.getHeight() != b.getHeight() ) ) {
            return Integer.MAX_VALUE;
        }
        int n = 0;
        for( int x = 0; x < a.getWidth(); ++x ) {
            for( int y = 0; y < a.getHeight(); ++y ) {
                if ( a.getRGB( x, y ) != b.getRGB( x, y ) ) {
                    ++n;
                }
            }
        }
        return n;
    }

    /** Pixels that differ from the image's top-left one (the background). */
    private static int ink( final BufferedImage img ) {
        final int bg = img.getRGB( 0, 0 );
        int n = 0;
        for( int x = 0; x < img.getWidth(); ++x ) {
            for( int y = 0; y < img.getHeight(); ++y ) {
                if ( img.getRGB( x, y ) != bg ) {
                    ++n;
                }
            }
        }
        return n;
    }

    private static boolean check( final boolean condition, final String message ) {
        if ( !condition ) {
            System.out.println( "  [LargeTreePaintTest] " + message );
        }
        return condition;
    }

    private LargeTreePaintTest() {
    }
}
