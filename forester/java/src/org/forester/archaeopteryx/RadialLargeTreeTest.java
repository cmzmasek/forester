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

import java.awt.Color;
import java.awt.Graphics2D;
import java.awt.GraphicsEnvironment;
import java.awt.Rectangle;
import java.awt.image.BufferedImage;
import java.util.HashSet;
import java.util.Set;

import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.Confidence;
import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.data.Property.AppliesTo;

/**
 * What a large tree's circular and unrooted paints leave undone, and that it does not show. Zoomed in, the branches,
 * dots and numbers out of view are not handed to the graphics: the picture equals, pixel for pixel, the one that draws
 * them all, wherever the view stands and with thick branches. The overview's miniature is drawn once and kept: a
 * scroll reuses it, and it follows a turn of the figure, a search, a collapse, an edit and a change from phylogram to
 * cladogram. In the unrooted layout the miniature stays in its box however far one zooms in (it grew with the figure,
 * and the box that marks the view stood beside the part in view). Headful; a green no-op when headless.
 */
public final class RadialLargeTreeTest {

    private static final int    DEPTH = 11; // 2,048 tips
    private static final String COLOR = "data:kind";

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "RadialLargeTree: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        // the small tree for its branches: a large one's are drawn thin whatever width is set
        return inWindow( DEPTH, RadialLargeTreeTest::run ) & inWindow( 6, RadialLargeTreeTest::thickBranches );
    }

    private interface Body {

        void run( MainFrame mf, LayoutIcon.Kind kind, boolean[] ok );
    }

    private static boolean inWindow( final int depth, final Body body ) {
        final MainFrame[] mf = new MainFrame[ 1 ];
        final boolean[] ok = { true };
        try {
            final Phylogeny phy = new Phylogeny();
            phy.setRoot( grow( depth, new int[ 1 ] ) );
            phy.setRooted( true );
            phy.externalNodesHaveChanged();
            SwingUtilities.invokeAndWait( () -> mf[ 0 ] = MainFrameApplication
                    .createInstance( new Phylogeny[] { phy }, new Configuration(), "radial" ) );
            TestWindows.settle( mf[ 0 ]._window, 900, 700 );
            SwingUtilities.invokeAndWait( () -> {
                try {
                    for( final LayoutIcon.Kind kind : new LayoutIcon.Kind[] { LayoutIcon.Kind.CIRCULAR,
                            LayoutIcon.Kind.UNROOTED } ) {
                        body.run( mf[ 0 ], kind, ok );
                    }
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

    private static void run( final MainFrame mf, final LayoutIcon.Kind kind, final boolean[] ok ) {
        final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
        final ControlPanel cp = tp.getControlPanel();
        final String k = kind.name();
        tp.getOptions().setPulseFoundNodes( false );
        cp.getLayoutButton( kind ).doClick();
        cp.setCheckbox( DisplayOption.WRITE_CONFIDENCE_VALUES, true );
        tp.setColorByPropertyRef( COLOR );
        cp.displayedPhylogenyMightHaveChanged( true );
        mf.showWhole();
        mf._window.validate();
        ok[ 0 ] &= sameAsAll( tp, k + ", whole" );
        ok[ 0 ] &= check( tp.radialLinesSkippedForTest() == 0, k + ": seen whole, no branch is left out" );
        for( int i = 0; i < 12; ++i ) {
            cp.zoomStep( () -> cp.zoomInX( 1.25f, 1.25f ) );
        }
        mf._window.validate();
        final int nodes = tp.getPhylogeny().getNodeCount();
        for( final double[] at : new double[][] { { 0.5, 0.5 }, { 0.2, 0.4 }, { 0.75, 0.6 }, { 0.45, 0.15 }, { 0.55, 0.85 } } ) {
            scroll( tp, at[ 0 ], at[ 1 ] );
            ok[ 0 ] &= sameAsAll( tp, k + ", zoomed in, at " + at[ 0 ] + ", " + at[ 1 ] );
            ok[ 0 ] &= check( ( tp.radialLinesSkippedForTest() * 2 ) > nodes, k + ": most branches are out of view and left "
                    + "out: " + tp.radialLinesSkippedForTest() + " of " + nodes );
        }
        overview( mf, tp, cp, k, ok );
    }

    private static void thickBranches( final MainFrame mf, final LayoutIcon.Kind kind, final boolean[] ok ) {
        final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
        final ControlPanel cp = tp.getControlPanel();
        cp.getLayoutButton( kind ).doClick();
        mf.showWhole();
        for( int i = 0; i < 12; ++i ) {
            cp.zoomStep( () -> cp.zoomInX( 1.25f, 1.25f ) );
        }
        mf._window.validate();
        final float width = tp.getOptions().getDefaultBranchWidth();
        int thin = 0, thick = 0;
        for( int i = 0; i <= 40; ++i ) { // an edge of the view just past a branch, somewhere on the way
            scroll( tp, 0.2 + ( i * 0.0151 ), 0.5 );
            tp.getOptions().setDefaultBranchWidth( 1 );
            thin += ink( paint( tp ) );
            tp.getOptions().setDefaultBranchWidth( 23 );
            ok[ 0 ] &= sameAsAll( tp, kind + ", branches 23 px wide, step " + i );
            thick += ink( paint( tp ) );
        }
        tp.getOptions().setDefaultBranchWidth( width );
        ok[ 0 ] &= check( thick > ( 2 * thin ), kind + ": precondition: the branches are thick: " + thick + " px of ink, "
                + thin + " with thin ones" );
    }

    private static int ink( final BufferedImage img ) {
        int n = 0;
        for( int y = 0; y < img.getHeight(); ++y ) {
            for( int x = 0; x < img.getWidth(); ++x ) {
                n += img.getRGB( x, y ) != Color.WHITE.getRGB() ? 1 : 0;
            }
        }
        return n;
    }

    private static void overview( final MainFrame mf, final TreePanel tp, final ControlPanel cp, final String k,
                                  final boolean[] ok ) {
        scroll( tp, 0.5, 0.5 );
        ok[ 0 ] &= check( tp.getOptions().isShowOverview() && tp.isOvOn(), k + ": precondition: the overview is shown" );
        ok[ 0 ] &= miniature( tp, k + ", zoomed in" );
        final int draws = tp.overviewImageDrawsForTest();
        scroll( tp, 0.3, 0.6 );
        ok[ 0 ] &= miniature( tp, k + ", scrolled" );
        ok[ 0 ] &= check( tp.overviewImageDrawsForTest() == draws, k + ": a scroll reuses the miniature, drew it "
                + ( tp.overviewImageDrawsForTest() - draws ) + " times" );
        BufferedImage before = corner( tp );
        tp.rotateRadial( true );
        tp.rotateRadial( true );
        mf._window.validate();
        ok[ 0 ] &= follows( tp, before, k + ", the figure turned" );
        before = corner( tp );
        final Set<Long> found = new HashSet<>();
        int i = 0;
        for( final PhylogenyNode n : tp.getPhylogeny().getExternalNodes() ) {
            if ( ( i++ % 32 ) == 0 ) {
                found.add( n.getId() );
            }
        }
        tp.setFoundNodes0( found );
        ok[ 0 ] &= follows( tp, before, k + ", with search hits" );
        // as many other tips shift-clicked and those let go, before the next paint: the same set, of the same size
        before = corner( tp );
        final Set<Long> same_set = tp.getFoundNodes0();
        final Set<Long> old = new HashSet<>( found );
        i = 0;
        for( final PhylogenyNode n : tp.getPhylogeny().getExternalNodes() ) {
            if ( ( i++ % 32 ) == 20 ) {
                tp.selectNode( n );
            }
        }
        for( final PhylogenyNode n : tp.getPhylogeny().getExternalNodes() ) {
            if ( old.contains( n.getId() ) ) {
                tp.selectNode( n );
            }
        }
        ok[ 0 ] &= check( ( tp.getFoundNodes0() == same_set ) && ( ( same_set.size() - old.size() ) == 0 )
                && !same_set.equals( old ), k + ": precondition: other tips in the same set, " + same_set.size() );
        ok[ 0 ] &= follows( tp, before, k + ", another selection of the same size" );
        tp.setFoundNodes0( null );
        before = corner( tp );
        tp.getPhylogeny().getRoot().getChildNode( 0 ).getChildNode( 1 ).setCollapse( true );
        ok[ 0 ] &= follows( tp, before, k + ", a quarter of the tree collapsed" );
        tp.getPhylogeny().getRoot().getChildNode( 0 ).getChildNode( 1 ).setCollapse( false );
        before = corner( tp );
        for( final PhylogenyNode n : tp.getPhylogeny().getRoot().getChildNode( 1 ).getAllExternalDescendants() ) {
            n.setDistanceToParent( 0.001 );
        }
        tp.setEdited( true );
        ok[ 0 ] &= follows( tp, before, k + ", an edit of branch lengths" );
        before = corner( tp );
        tp.getPhylogeny().getRoot().swapChildren();
        tp.setNodeInPreorderToNull();
        tp.getPhylogeny().getRoot().getChildNode( 0 ).setDistanceToParent( 0.3 );
        ok[ 0 ] &= follows( tp, before, k + ", the two halves swapped" );
        // in its box however far one zooms
        for( final int steps : new int[] { 0, 5, 5 } ) {
            for( int s = 0; s < steps; ++s ) {
                cp.zoomStep( () -> cp.zoomInX( 1.15f, 1.15f ) );
            }
            mf._window.validate();
            scroll( tp, 0.5, 0.5 );
            final Rectangle box = tp.overviewAreaForTest(); // the box and 20 px about it, the image's whole room
            final BufferedImage with = miniatureOnly( tp );
            final Rectangle vr = tp.getVisibleRect();
            int in = 0, rim = 0;
            for( int y = 0; y < box.height; ++y ) {
                for( int x = 0; x < box.width; ++x ) {
                    final boolean ink = ( with.getRGB( x, y ) >>> 24 ) != 0;
                    in += ink ? 1 : 0;
                    rim += ink && ( ( x < 15 ) || ( y < 15 ) || ( x >= ( box.width - 15 ) ) || ( y >= ( box.height - 15 ) ) ) ? 1 : 0;
                }
            }
            ok[ 0 ] &= check( ( in > 200 ) && ( rim == 0 ), k + ", canvas " + tp.getWidth() + " px, view " + vr.width
                    + ": the miniature stays in its box: " + in + " px of ink, " + rim + " beside the box" );
        }
    }

    private static BufferedImage miniatureOnly( final TreePanel tp ) {
        paint( tp );
        return tp.overviewImageForTest();
    }

    /** The overview's corner of a paint, its miniature from the image. */
    private static BufferedImage corner( final TreePanel tp ) {
        final BufferedImage img = paint( tp );
        final Rectangle box = tp.overviewAreaForTest(), vr = tp.getVisibleRect();
        final int x = Math.max( 0, box.x - vr.x ), y = Math.max( 0, box.y - vr.y );
        return img.getSubimage( x, y, box.width - 20, box.height - 20 );
    }

    /** The miniature from its image equals the one drawn line by line -- up to the rounding of blending twice. */
    private static boolean miniature( final TreePanel tp, final String when ) {
        final BufferedImage kept = corner( tp ); // FIRST: whatever image the panel holds, stale or not
        tp.setNoOverviewImageForTest( true );
        final BufferedImage drawn = corner( tp );
        tp.setNoOverviewImageForTest( false );
        int off = 0;
        for( int y = 0; y < kept.getHeight(); ++y ) {
            for( int x = 0; x < kept.getWidth(); ++x ) {
                off += channel( kept.getRGB( x, y ), drawn.getRGB( x, y ) ) > 12 ? 1 : 0;
            }
        }
        return check( off <= 25, when + ": the kept miniature is not the one drawn anew: " + off + " px" );
    }

    /** ...and something did change, so that a stale image would have shown. */
    private static boolean follows( final TreePanel tp, final BufferedImage before, final String when ) {
        tp.setNoOverviewImageForTest( true );
        final BufferedImage now = corner( tp );
        tp.setNoOverviewImageForTest( false );
        int changed = 0;
        for( int y = 0; y < now.getHeight(); ++y ) {
            for( int x = 0; x < now.getWidth(); ++x ) {
                changed += channel( now.getRGB( x, y ), before.getRGB( x, y ) ) > 12 ? 1 : 0;
            }
        }
        return check( changed > 100, when + ": precondition: the corner looks different, " + changed + " px" )
                & miniature( tp, when );
    }

    private static int channel( final int p, final int q ) {
        int max = 0;
        for( int c = 0; c < 24; c += 8 ) {
            max = Math.max( max, Math.abs( ( ( p >> c ) & 255 ) - ( ( q >> c ) & 255 ) ) );
        }
        return max;
    }

    /** The paint equals the one that leaves nothing out (whose counters it must not be read by: painted second). */
    private static boolean sameAsAll( final TreePanel tp, final String when ) {
        tp.setNoViewCullForTest( true );
        final BufferedImage all = paint( tp );
        final int none = tp.radialLinesSkippedForTest();
        tp.setNoViewCullForTest( false );
        final BufferedImage some = paint( tp );
        int off = 0, ink = 0;
        for( int y = 0; y < all.getHeight(); ++y ) {
            for( int x = 0; x < all.getWidth(); ++x ) {
                off += all.getRGB( x, y ) != some.getRGB( x, y ) ? 1 : 0;
                ink += all.getRGB( x, y ) != Color.WHITE.getRGB() ? 1 : 0;
            }
        }
        return check( ( none == 0 ) && ( ink > 500 ), when + ": precondition: the reference leaves nothing out and shows a tree ("
                + ink + " px)" ) & check( off == 0, when + ": " + off + " px differ from the paint that draws everything" );
    }

    private static void scroll( final TreePanel tp, final double x, final double y ) {
        final Rectangle vr = tp.getVisibleRect();
        tp.scrollRectToVisible( new Rectangle( (int) ( x * ( tp.getWidth() - vr.width ) ),
                                               (int) ( y * ( tp.getHeight() - vr.height ) ), vr.width, vr.height ) );
    }

    private static BufferedImage paint( final TreePanel tp ) {
        final Rectangle vr = tp.getVisibleRect();
        final BufferedImage img = new BufferedImage( vr.width, vr.height, BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = img.createGraphics();
        g.translate( -vr.x, -vr.y );
        g.setClip( vr );
        tp.paintComponent( g );
        g.dispose();
        return img;
    }

    private static PhylogenyNode grow( final int depth, final int[] counter ) {
        final PhylogenyNode n = new PhylogenyNode();
        final int k = counter[ 0 ]++;
        n.setDistanceToParent( 0.02 + ( ( k % 7 ) * 0.013 ) + ( ( k % 11 ) * 0.004 ) );
        if ( depth == 0 ) {
            n.setName( "tip_" + k );
            final PropertiesList pl = new PropertiesList();
            pl.addProperty( new Property( COLOR, "kind " + ( ( ( k * 7919 ) % 10007 ) % 6 ), "", "xsd:string", AppliesTo.NODE ) );
            n.getNodeData().setProperties( pl );
            return n;
        }
        n.addAsChild( grow( depth - 1, counter ) );
        n.addAsChild( grow( depth - 1, counter ) );
        n.getBranchData().addConfidence( new Confidence( 50.5 + ( k % 50 ), "bootstrap" ) );
        return n;
    }

    private static boolean check( final boolean ok, final String what ) {
        if ( !ok ) {
            System.out.println( "  [RadialLargeTreeTest] " + what );
        }
        return ok;
    }
}
