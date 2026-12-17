// Tests for the large-tree shortcuts of the rectangular screen paint with the root at the top or bottom.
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
import java.awt.Rectangle;
import java.awt.image.BufferedImage;
import java.util.Arrays;

import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.Confidence;

/**
 * With the root at the top or the bottom a large tree is painted with the shortcuts it has with the root at the left
 * (LargeTreePaintTest, LargeTreeDetailTest):
 * <ul>
 * <li>zoomed in, the subtrees out of view are laid out and not drawn, and the paint equals, pixel for pixel, the one
 * that skips nothing -- at five places along the tips, in each tip-label direction, with auto-hide on and off, with
 * the tips' labels off, with clades collapsed; a name that reaches into the view from a node far outside it (an
 * internal node's, a tip's, a collapsed clade's) is drawn;</li>
 * <li>the support values: a repaint builds no label anew and claims no place again, and draws only those in view;</li>
 * <li>the whole tree in view, its tips twenty or more to a pixel: a subtree thinner than a pixel is one line, the
 * picture keeping its extent and its ink; less dense, and in an export, every branch is drawn.</li>
 * </ul>
 * Headful; a green no-op when headless.
 */
public final class VerticalLargeTreeTest {

    private static final LayoutIcon.Kind[] KINDS = { LayoutIcon.Kind.ROOT_TOP, LayoutIcon.Kind.ROOT_BOTTOM };
    private static final String            LONG  = "a clade whose name is far longer than any tip's and runs along the "
            + "tips for many hundreds of pixels, out of its own rows and into those of clades well away from it, so that "
            + "it is seen where none of its own tips are";

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "VerticalLargeTree: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        boolean ok = true;
        for( final LayoutIcon.Kind kind : KINDS ) {
            ok &= zoomedIn( kind );
            ok &= wholeTree( kind );
        }
        return ok;
    }

    // ---------------------------------------- zoomed in ----------------------------------------
    private static boolean zoomedIn( final LayoutIcon.Kind kind ) {
        final String k = kind.name();
        return inWindow( tree( 11 ), ( mf, tp, cp ) -> {
            boolean ok = true;
            cp.getLayoutButton( kind ).doClick();
            cp.setCheckbox( DisplayOption.WRITE_CONFIDENCE_VALUES, true );
            cp.setCheckbox( DisplayOption.DISPLAY_INTERNAL_DATA, true );
            cp.setCheckbox( DisplayOption.SHORTEN_LABELS, false ); // the long name below whole
            tp.getOptions().setShowOverview( false );
            tp.setOvOn( false );
            mf.getMainPanel().getTreeFontSet().setUserFontSize( 12 ); // the same size on every platform
            cp.displayedPhylogenyMightHaveChanged( true );
            mf.showWhole();
            for( int i = 0; ( i < 40 ) && ( tp.getYdistance() < 8 ); ++i ) {
                cp.zoomInY( 1.5f );
            }
            cp.zoomInX( 2.5f, 2.5f ); // the branches long enough for the internal names
            mf._window.validate();
            final int nodes = tp.getPhylogeny().getNodeCount();
            final int internal = nodes - tp.getPhylogeny().getNumberOfExternalNodes() - 1; // the root has no support
            ok &= check( tp.isVerticalOrientation(), k + ": precondition: the orientation took" );
            ok &= check( tp.getWidth() > ( 5 * tp.getVisibleRect().width ), k + ": precondition: the panel (" + tp.getWidth()
                    + " px) is several viewports wide" );
            // most of the tree is skipped, and few of the support values drawn
            scrollTo( mf, tp, 0.5 );
            paint( tp );
            final int[] work = tp.supportLabelWorkForTest();
            ok &= check( ( tp.nodesSkippedUnseenForTest() * 2 ) > nodes, k + ": zoomed in, most of the tree is laid out and "
                    + "not drawn: " + tp.nodesSkippedUnseenForTest() + " of " + nodes + " nodes" );
            tp.setNoViewCullForTest( true );
            paint( tp );
            final int all = tp.supportLabelWorkForTest()[ 0 ];
            tp.setNoViewCullForTest( false );
            ok &= check( ( work[ 0 ] > 0 ) && ( ( work[ 0 ] * 5 ) < all ), k + ": the support values in view are a small part "
                    + "of all: drew " + work[ 0 ] + " of " + all );
            // support labels: built once, claimed once
            tp.setNodeInPreorderToNull(); // forget
            final BufferedImage first = paint( tp );
            ok &= check( tp.supportLabelWorkForTest()[ 1 ] == internal, k + ": precondition: the first paint builds every "
                    + "support label: " + tp.supportLabelWorkForTest()[ 1 ] + " of " + internal );
            ok &= check( same( first, paint( tp ) ), k + ": a repaint equals the first paint" );
            ok &= check( tp.supportLabelWorkForTest()[ 1 ] == 0, k + ": a repaint builds no support label anew: "
                    + tp.supportLabelWorkForTest()[ 1 ] );
            int[] claims = tp.claimWorkForTest();
            ok &= check( ( claims[ 0 ] > 100 ) && ( claims[ 1 ] == 0 ), k + ": a repaint claims no place again: "
                    + Arrays.toString( claims ) );
            scrollTo( mf, tp, 0.2 );
            paint( tp );
            claims = tp.claimWorkForTest();
            ok &= check( ( claims[ 0 ] > 100 ) && ( claims[ 1 ] == 0 ), k + ": nor does a scroll: " + Arrays.toString( claims ) );
            // closer together: some values refused
            cp.zoomOutY( 0.3f );
            mf._window.validate();
            paint( tp );
            paint( tp );
            ok &= check( ( tp.numbersDrawnForTest() > 50 ) && ( tp.numbersSuppressedForTest() > 50 ), k + ": precondition: "
                    + "crowded, " + tp.numbersDrawnForTest() + " values drawn, " + tp.numbersSuppressedForTest() + " refused" );
            ok &= matches( mf, tp, true, k + ", crowded" );
            // with the branch lengths written too, nothing is remembered, and both numbers stand where they did
            cp.setCheckbox( DisplayOption.WRITE_BRANCH_LENGTH_VALUES, true );
            ok &= matches( mf, tp, false, k + ", with branch lengths" );
            ok &= check( Arrays.equals( tp.claimWorkForTest(), new int[] { 0, 0, 0 } ), k + ": with branch lengths written no "
                    + "claim is remembered" );
            cp.setCheckbox( DisplayOption.WRITE_BRANCH_LENGTH_VALUES, false );
            cp.zoomInY( 1 / 0.3f );
            mf._window.validate();
            // every direction a tip label can take
            for( final Options.TIP_LABEL_DIRECTION d : Options.TIP_LABEL_DIRECTION.values() ) {
                tp.getOptions().setTipLabelDirection( d );
                cp.displayedPhylogenyMightHaveChanged( true );
                mf._window.validate();
                ok &= matches( mf, tp, true, k + ", tip labels " + d );
            }
            tp.getOptions().setTipLabelDirection( Options.TIP_LABEL_DIRECTION.AUTO );
            // a name reaching into the view from outside: the node's rows end far to the right of the viewport
            final PhylogenyNode[] order = tp.paintOrderForTest();
            PhylogenyNode named = null;
            for( int i = order.length / 2; ( i < order.length ) && ( named == null ); ++i ) {
                if ( order[ i ].getNumberOfExternalNodes() == 8 ) {
                    named = order[ i ];
                }
            }
            // the only internal name on the tree: with auto-hide on a name gives way to any other in its place, and where
            // the others stand depends on the platform's font (red on Linux, 2026-12-17)
            for( final PhylogenyNode n : order ) {
                if ( n.isInternal() ) {
                    n.setName( "" );
                }
            }
            final String plain = named.getName();
            named.setName( LONG );
            for( final boolean hide : new boolean[] { true, false } ) {
                cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, hide );
                cp.setCheckbox( DisplayOption.DISPLAY_EXTERNAL_DATA, true );
                tp.setEdited( true );
                ok &= reaches( mf, tp, named, true, k + ", an internal node's name, auto-hide " + hide );
            }
            cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, true );
            // a tip's upright label, centred on its tip: it reaches half its length either way
            named.setName( plain );
            final PhylogenyNode tip = named.getAllExternalDescendants().get( 0 );
            final String tip_name = tip.getName();
            tip.setName( LONG );
            tp.setEdited( true );
            tp.getOptions().setTipLabelDirection( Options.TIP_LABEL_DIRECTION.HORIZONTAL );
            cp.displayedPhylogenyMightHaveChanged( true );
            mf._window.validate();
            ok &= reaches( mf, tp, tip, false, k + ", a tip's label" );
            tip.setName( tip_name );
            named.setName( LONG );
            tp.setEdited( true );
            // ...and a collapsed clade's, whose label starts at the clade: reached from the left; with the tips' labels
            // off, when nothing is reserved for a label
            tp.collapse( named );
            for( final boolean external : new boolean[] { true, false } ) {
                cp.setCheckbox( DisplayOption.DISPLAY_EXTERNAL_DATA, external );
                tp.getOptions().setTipLabelDirection( Options.TIP_LABEL_DIRECTION.HORIZONTAL ); // upright: along the tips
                cp.displayedPhylogenyMightHaveChanged( true );
                mf._window.validate();
                ok &= reaches( mf, tp, named, false, k + ", a collapsed clade's name, tip labels " + external );
                ok &= matches( mf, tp, true, k + ", a collapsed clade, tip labels " + external );
            }
            named.setName( plain );
            return ok;
        } );
    }

    /** With the view moved until {@code node}'s rows lie far outside it, the name it carries still shows in it, and the
     *  paint equals the one that skips nothing. */
    private static boolean reaches( final MainFrame mf, final TreePanel tp, final PhylogenyNode node, final boolean leftward,
                                    final String when ) {
        boolean ok = true;
        paint( tp );
        final Rectangle vr = tp.getVisibleRect();
        final double x = tp.screenPointFor( node ).x;
        // the clade is 8 rows wide, the margin 200 px and a tip label's length: 420 px past the edge is beyond it all
        final int left = (int) ( leftward ? ( x - 420 - vr.width ) : ( x + 420 ) );
        // the internal node's name stands beside the middle of its branch, the clade's past the end of its wedge
        final double depth = leftward ? ( ( node.getXcoord() + node.getParent().getXcoord() ) / 2 )
                : ( node.isExternal() && !node.isCollapse() ) ? node.getXcoord() : tp.collapsedWedgeRectangular( node )[ 3 ];
        final int top = (int) Math.max( 0, tp.screenPoint( depth, node.getYcoord() ).y - ( vr.height / 2.0 ) );
        tp.scrollRectToVisible( new Rectangle( left, top, vr.width, vr.height ) );
        mf._window.validate();
        ok &= check( Math.abs( tp.getVisibleRect().x - left ) <= 1, when + ": precondition: the view moved to " + left + ": "
                + tp.getVisibleRect().x );
        final String name = node.getName();
        final BufferedImage fast = paint( tp );
        tp.setNoViewCullForTest( true );
        final BufferedImage reference = paint( tp );
        // the same with the name's ink gone (written in spaces of no ink: the box goes with it, nothing else is near)
        node.setName( "x" );
        final BufferedImage without = paint( tp );
        node.setName( name );
        tp.setNoViewCullForTest( false );
        ok &= check( differing( reference, without ) > 200, when + ": precondition: the name reaches into the view ("
                + differing( reference, without ) + " px of it)" );
        ok &= check( same( fast, reference ), when + ": it is drawn there (" + differing( fast, reference ) + " px differ)" );
        return ok;
    }

    /** At five places along the tips, the paint that skips what is out of view, and remembers its claims, equals the
     *  one that does neither; the same numbers are drawn and refused. {@code skips}: whether nodes are to be skipped. */
    private static boolean matches( final MainFrame mf, final TreePanel tp, final boolean skips, final String when ) {
        boolean ok = true;
        int ink = 0;
        for( final double at : new double[] { 0.0, 0.13, 0.5, 0.77, 1.0 } ) {
            scrollTo( mf, tp, at );
            final BufferedImage fast = paint( tp );
            final int drawn = tp.numbersDrawnForTest(), refused = tp.numbersSuppressedForTest();
            ok &= check( ( tp.nodesSkippedUnseenForTest() > 0 ) == skips, when + ", at " + at + ": nodes skipped: "
                    + tp.nodesSkippedUnseenForTest() );
            tp.setNoViewCullForTest( true );
            tp.setNoClaimMemoForTest( true );
            final BufferedImage reference = paint( tp );
            tp.setNoViewCullForTest( false );
            tp.setNoClaimMemoForTest( false );
            ink += ink( reference );
            ok &= check( same( fast, reference ), when + ", at " + at + ": the paint must equal the one without the shortcuts ("
                    + differing( fast, reference ) + " px differ)" );
            ok &= check( ( drawn == tp.numbersDrawnForTest() ) && ( refused == tp.numbersSuppressedForTest() ), when + ", at "
                    + at + ": the same numbers drawn and refused: " + drawn + "/" + refused + " against "
                    + tp.numbersDrawnForTest() + "/" + tp.numbersSuppressedForTest() );
        }
        ok &= check( ink > 5000, when + ": precondition: a tree is shown (" + ink + " px of it at five places)" );
        return ok;
    }

    // ---------------------------------------- the whole tree in view ----------------------------------------
    private static boolean wholeTree( final LayoutIcon.Kind kind ) {
        final String k = kind.name();
        return inWindow( tree( 15 ), ( mf, tp, cp ) -> { // 32,768 tips: the window is wider than it is tall
            boolean ok = true;
            cp.getLayoutButton( kind ).doClick();
            tp.getOptions().setShowOverview( false );
            tp.setOvOn( false );
            mf.showWhole();
            mf._window.validate();
            final int tips = tp.getPhylogeny().getNumberOfExternalNodes();
            ok &= check( tp.isVerticalOrientation(), k + ": precondition: the orientation took" );
            ok &= check( ( 2 * tp.getYdistance() ) < TreePanel.LOD_MAX_ROW_SPACING, k + ": precondition: the tips are "
                    + ( 2 * tp.getYdistance() ) + " px apart" );
            final BufferedImage lod = paint( tp );
            final int lines = tp.subtreesDrawnAsLinesForTest();
            tp.setNoLevelOfDetailForTest( true );
            final BufferedImage full = paint( tp );
            tp.setNoLevelOfDetailForTest( false );
            ok &= check( ( lines > 100 ) && ( lines < ( tips / 8 ) ), k + ": subtrees are drawn as lines, far fewer than the "
                    + tips + " tips: " + lines );
            ok &= check( !same( lod, full ), k + ": precondition: the level of detail changes the picture" );
            final int[] a = inkBox( full ), b = inkBox( lod );
            for( int i = 0; i < 4; ++i ) {
                ok &= check( Math.abs( a[ i ] - b[ i ] ) <= 1, k + ": the picture keeps its extent: " + Arrays.toString( a )
                        + " against " + Arrays.toString( b ) );
            }
            final int stray = inkAwayFrom( lod, full ), lost = inkAwayFrom( full, lod );
            ok &= check( stray == 0, k + ": every inked pixel is at or beside ink of the full picture: " + stray + " are not" );
            ok &= check( ( lost * 50 ) < ink( full ), k + ": and little is lost: " + lost + " of " + ink( full ) + " px" );
            // an export draws every branch
            final Rectangle vr = tp.getVisibleRect();
            final BufferedImage export = new BufferedImage( vr.width, vr.height, BufferedImage.TYPE_INT_RGB );
            final Graphics2D g = export.createGraphics();
            tp.paintPhylogeny( g, false, true, vr.width, vr.height, 0, 0 );
            g.dispose();
            ok &= check( ink( export ) > 1000, k + ": precondition: the export shows the tree" );
            ok &= check( tp.subtreesDrawnAsLinesForTest() == 0, k + ": an export draws every branch" );
            // less dense: every branch, pixel for pixel
            for( int i = 0; ( i < 60 ) && ( ( 2 * tp.getYdistance() ) < TreePanel.LOD_MAX_ROW_SPACING ); ++i ) {
                cp.zoomInY( 1.1f );
            }
            mf._window.validate();
            final BufferedImage above = paint( tp );
            ok &= check( tp.subtreesDrawnAsLinesForTest() == 0, k + ": with the tips " + ( 2 * tp.getYdistance() )
                    + " px apart every branch is drawn" );
            tp.setNoLevelOfDetailForTest( true );
            ok &= check( same( above, paint( tp ) ), k + ": ...and the picture is the one without the shortcut" );
            return ok;
        } );
    }

    // ---------------------------------------- tools ----------------------------------------
    private interface Body {

        boolean run( MainFrame mf, TreePanel tp, ControlPanel cp );
    }

    private static boolean inWindow( final Phylogeny phy, final Body body ) {
        final MainFrame[] mf = new MainFrame[ 1 ];
        final boolean[] ok = { true };
        try {
            SwingUtilities.invokeAndWait( () -> mf[ 0 ] = MainFrameApplication
                    .createInstance( new Phylogeny[] { phy }, new Configuration(), "vertical" ) );
            TestWindows.settle( mf[ 0 ]._window, 900, 700 );
            SwingUtilities.invokeAndWait( () -> {
                try {
                    final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                    tp.getOptions().setPulseFoundNodes( false );
                    ok[ 0 ] = body.run( mf[ 0 ], tp, tp.getControlPanel() );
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

    /** A balanced tree of 2^depth tips, varied branch lengths, a support value and a name on internal nodes. */
    private static Phylogeny tree( final int depth ) {
        final Phylogeny phy = new Phylogeny();
        phy.setRoot( grow( depth, new int[ 1 ] ) );
        phy.setRooted( true );
        phy.externalNodesHaveChanged();
        return phy;
    }

    private static PhylogenyNode grow( final int depth, final int[] counter ) {
        final PhylogenyNode n = new PhylogenyNode();
        final int k = counter[ 0 ]++;
        n.setDistanceToParent( 0.02 + ( ( k % 7 ) * 0.013 ) + ( ( k % 11 ) * 0.004 ) );
        if ( depth == 0 ) {
            n.setName( "tip_" + k );
            return n;
        }
        n.addAsChild( grow( depth - 1, counter ) );
        n.addAsChild( grow( depth - 1, counter ) );
        n.getBranchData().addConfidence( new Confidence( 50.5 + ( k % 50 ), "bootstrap" ) );
        if ( ( k % 5 ) == 0 ) {
            n.setName( "c" + k );
        }
        return n;
    }

    private static void scrollTo( final MainFrame mf, final TreePanel tp, final double fraction ) {
        final Rectangle vr = tp.getVisibleRect();
        tp.scrollRectToVisible( new Rectangle( (int) Math.round( fraction * ( tp.getWidth() - vr.width ) ),
                                               (int) Math.round( 0.6 * ( tp.getHeight() - vr.height ) ), vr.width,
                                               vr.height ) );
        mf._window.validate();
    }

    private static BufferedImage paint( final TreePanel tp ) {
        final Rectangle vr = tp.getVisibleRect();
        final BufferedImage img = new BufferedImage( vr.width, vr.height, BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = img.createGraphics();
        g.setRenderingHints( tp.screenRenderingHintsForTest() );
        g.translate( -vr.x, -vr.y );
        g.setClip( vr );
        tp.paintPhylogeny( g, false, false, 0, 0, 0, 0 );
        g.dispose();
        return img;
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

    private static boolean isInk( final BufferedImage img, final int x, final int y ) {
        return ( img.getRGB( x, y ) & 0xFFFFFF ) != ( img.getRGB( 0, 0 ) & 0xFFFFFF );
    }

    private static int ink( final BufferedImage img ) {
        int n = 0;
        for( int x = 0; x < img.getWidth(); ++x ) {
            for( int y = 0; y < img.getHeight(); ++y ) {
                if ( isInk( img, x, y ) ) {
                    ++n;
                }
            }
        }
        return n;
    }

    /** { min x, min y, max x, max y } of the ink. */
    private static int[] inkBox( final BufferedImage img ) {
        final int[] box = { Integer.MAX_VALUE, Integer.MAX_VALUE, -1, -1 };
        for( int x = 0; x < img.getWidth(); ++x ) {
            for( int y = 0; y < img.getHeight(); ++y ) {
                if ( isInk( img, x, y ) ) {
                    box[ 0 ] = Math.min( box[ 0 ], x );
                    box[ 1 ] = Math.min( box[ 1 ], y );
                    box[ 2 ] = Math.max( box[ 2 ], x );
                    box[ 3 ] = Math.max( box[ 3 ], y );
                }
            }
        }
        return box;
    }

    /** How many inked pixels of {@code a} have no ink of {@code b} at them or at one of their eight neighbours. */
    private static int inkAwayFrom( final BufferedImage a, final BufferedImage b ) {
        int n = 0;
        for( int x = 0; x < a.getWidth(); ++x ) {
            for( int y = 0; y < a.getHeight(); ++y ) {
                if ( !isInk( a, x, y ) ) {
                    continue;
                }
                boolean near = false;
                for( int u = Math.max( 0, x - 1 ); ( u <= Math.min( x + 1, b.getWidth() - 1 ) ) && !near; ++u ) {
                    for( int v = Math.max( 0, y - 1 ); ( v <= Math.min( y + 1, b.getHeight() - 1 ) ) && !near; ++v ) {
                        near = isInk( b, u, v );
                    }
                }
                if ( !near ) {
                    ++n;
                }
            }
        }
        return n;
    }

    private static boolean check( final boolean condition, final String message ) {
        if ( !condition ) {
            System.out.println( "  [VerticalLargeTreeTest] " + message );
        }
        return condition;
    }

    private VerticalLargeTreeTest() {
    }
}
