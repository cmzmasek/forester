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
 * A very large tree seen whole is painted to an image in memory, its tip dots written straight into the pixels, and
 * handed to the screen once ({@link TreePanel}, paintThroughMemory); rows of dots that later dots bury are not written.
 * The picture must be, pixel for pixel, the one painted call by call: with the root left, at the top and at the bottom,
 * at one and at two device pixels to a pixel, with Color by, Size by and both, with tips that have no value, with
 * support values, support-coloured branches (no level of detail), search hits and pies, zoomed in depth and scrolled, in
 * a repaint of a part of the view (which leaves the rest alone). Most rows are in fact left out, and a tree shown less
 * densely, or through a frame that does not fall on whole pixels, takes the ordinary way and holds no image. Headful; a
 * green no-op when headless.
 */
public final class MemoryPaintTest {

    private static final int    DEPTH = 14; // 16,384 tips
    private static final String COLOR = "beast:kind"; // a name the ancestral pies read too
    private static final String SIZE  = "data:amount";

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "MemoryPaint: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        final MainFrame[] mf = new MainFrame[ 1 ];
        final boolean[] ok = { true };
        try {
            final Phylogeny phy = tree();
            SwingUtilities.invokeAndWait( () -> mf[ 0 ] = MainFrameApplication
                    .createInstance( new Phylogeny[] { phy }, new Configuration(), "memory" ) );
            TestWindows.settle( mf[ 0 ]._window, 900, 600 );
            SwingUtilities.invokeAndWait( () -> {
                try {
                    run( mf[ 0 ], ok );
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

    private static void run( final MainFrame mf, final boolean[] ok ) {
        final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
        final ControlPanel cp = tp.getControlPanel();
        tp.getOptions().setPulseFoundNodes( false );
        for( final LayoutIcon.Kind kind : new LayoutIcon.Kind[] { LayoutIcon.Kind.ROOT_LEFT, LayoutIcon.Kind.ROOT_TOP,
                LayoutIcon.Kind.ROOT_BOTTOM } ) {
            final String k = kind.name();
            cp.getLayoutButton( kind ).doClick();
            show( mf, tp, COLOR, null );
            final int tips = tp.getPhylogeny().getNumberOfExternalNodes();
            ok[ 0 ] &= check( ( 2 * tp.getYdistance() ) < TreePanel.LOD_MAX_ROW_SPACING, k + ": precondition: dense, "
                    + ( 2 * tp.getYdistance() ) + " px a tip" );
            for( int scale = 1; scale <= 2; ++scale ) {
                ok[ 0 ] &= same( tp, scale, k + ", Color by" );
                final int size = Math.round( tp.baseDotSize() ) * scale;
                final int rows = tp.dotRowsWrittenInMemoryForTest();
                // three in four tips have a value
                ok[ 0 ] &= check( ( rows > 1000 ) && ( rows < ( ( tips * 3L * size ) / 4 / 2 ) ), k + ", scale " + scale
                        + ": the dots' rows that later dots bury are left out: wrote " + rows + " of "
                        + ( ( tips * 3L * size ) / 4 ) );
            }
            show( mf, tp, null, SIZE );
            ok[ 0 ] &= same( tp, 1, k + ", Size by" );
            show( mf, tp, COLOR, SIZE );
            ok[ 0 ] &= same( tp, 2, k + ", Color by and Size by" );
            show( mf, tp, null, null );
            ok[ 0 ] &= same( tp, 1, k + ", no dots" );
            ok[ 0 ] &= check( tp.dotRowsWrittenInMemoryForTest() == 0, k + ": without Color by no dot is written: "
                    + tp.dotRowsWrittenInMemoryForTest() );
            show( mf, tp, COLOR, null );
            cp.setCheckbox( DisplayOption.WRITE_CONFIDENCE_VALUES, true );
            ok[ 0 ] &= same( tp, 1, k + ", with support values" );
            cp.setCheckbox( DisplayOption.WRITE_CONFIDENCE_VALUES, false );
            tp.getOptions().setSupportVisualization( Options.SUPPORT_VISUALIZATION.COLOR_BRANCHES );
            cp.zoomInX( 0.8f, 0.8f ); // every tip elsewhere than the last paint put it
            mf._window.validate();
            ok[ 0 ] &= same( tp, 1, k + ", branches coloured by support" );
            ok[ 0 ] &= check( tp.dotRowsWrittenInMemoryForTest() > 1000, k + ": dots are written there too" );
            tp.getOptions().setSupportVisualization( Options.SUPPORT_VISUALIZATION.NONE );
            // marks drawn between the dots: search hits' boxes
            final Set<Long> found = new HashSet<>();
            int i = 0;
            for( final PhylogenyNode n : tp.getPhylogeny().getExternalNodes() ) {
                if ( ( i++ % 97 ) == 0 ) {
                    found.add( n.getId() );
                }
            }
            tp.setFoundNodes0( found );
            final BufferedImage hits = paint( tp, 1, false, null );
            tp.setFoundNodes0( null );
            ok[ 0 ] &= check( differing( hits, paint( tp, 1, false, null ) ) > 100, k + ": precondition: the hits show" );
            tp.setFoundNodes0( found );
            ok[ 0 ] &= same( tp, 1, k + ", with search hits" );
            tp.setFoundNodes0( null );
            // zoomed in depth: the panel larger than the view, the view anywhere on it, dots cut by its edges
            cp.zoomInX( 3f, 3f );
            mf._window.validate();
            for( final double at : new double[] { 0.37, 0.8 } ) {
                final Rectangle vr = tp.getVisibleRect();
                tp.scrollRectToVisible( new Rectangle( (int) ( at * ( tp.getWidth() - vr.width ) ),
                                                       (int) ( at * ( tp.getHeight() - vr.height ) ), vr.width, vr.height ) );
                mf._window.validate();
                final Rectangle now = tp.getVisibleRect();
                ok[ 0 ] &= check( ( now.x + now.y ) > 50, k + ": precondition: scrolled to " + now.x + ", " + now.y );
                ok[ 0 ] &= same( tp, 1, k + ", zoomed in depth, at " + at );
                ok[ 0 ] &= same( tp, 2, k + ", zoomed in depth, at " + at );
                ok[ 0 ] &= partial( tp, k + ", at " + at );
            }
            // a frame that does not fall on whole pixels: the ordinary way
            mf.showWhole();
            mf._window.validate();
            final BufferedImage odd = new BufferedImage( 100, 100, BufferedImage.TYPE_INT_RGB );
            final Graphics2D g = odd.createGraphics();
            g.scale( 1.5, 1.5 );
            tp.paintComponent( g );
            g.dispose();
            ok[ 0 ] &= check( ( tp.dotRowsWrittenInMemoryForTest() == -1 ) && !tp.holdsMemoryImageForTest(),
                              k + ": at one and a half pixels to a pixel the paint takes the ordinary way" );
            // ... and so does a tree shown less densely, which lets the image go
            paint( tp, 1, true, null );
            ok[ 0 ] &= check( tp.holdsMemoryImageForTest(), k + ": precondition: whole again, in memory again" );
            while ( ( 2 * tp.getYdistance() ) < TreePanel.LOD_MAX_ROW_SPACING ) {
                cp.zoomInY( 1.5f );
            }
            mf._window.validate();
            paint( tp, 1, true, null );
            ok[ 0 ] &= check( ( tp.dotRowsWrittenInMemoryForTest() == -1 ) && !tp.holdsMemoryImageForTest(),
                              k + ": less dense, it is painted the ordinary way and no image is held" );
            mf.showWhole();
            mf._window.validate();
        }
        // discs of many sizes, whose columns are not their rows, from the one orientation straight to the other
        for( int scale = 1; scale <= 2; ++scale ) {
            for( final LayoutIcon.Kind kind : new LayoutIcon.Kind[] { LayoutIcon.Kind.ROOT_LEFT, LayoutIcon.Kind.ROOT_TOP,
                    LayoutIcon.Kind.ROOT_LEFT } ) {
                cp.getLayoutButton( kind ).doClick();
                show( mf, tp, COLOR, SIZE );
                ok[ 0 ] &= same( tp, scale, kind.name() + ", many sizes, after another orientation" );
            }
        }
        // pies: a tip with one has no dot
        show( mf, tp, COLOR, null );
        paint( tp, 1, true, null );
        final int dots = tp.dotRowsWrittenInMemoryForTest();
        tp.setAncestralPieTrait( "kind" );
        ok[ 0 ] &= same( tp, 1, "with ancestral pies" );
        ok[ 0 ] &= check( tp.isShowAncestralPies() && ( tp.dotRowsWrittenInMemoryForTest() < ( dots / 10 ) ),
                          "a tip with a pie has no dot: " + tp.dotRowsWrittenInMemoryForTest() + " rows written, " + dots
                                  + " without pies" );
        tp.setAncestralPieTrait( null );
    }

    private static void show( final MainFrame mf, final TreePanel tp, final String color, final String size ) {
        tp.setColorByPropertyRef( color );
        tp.setSizeByPropertyRef( size );
        tp.getControlPanel().displayedPhylogenyMightHaveChanged( true );
        mf.showWhole();
        mf._window.validate();
    }

    /** The paint through memory, taken first, equals the one that makes every call to the surface itself. */
    private static boolean same( final TreePanel tp, final int scale, final String when ) {
        final BufferedImage memory = paint( tp, scale, true, null );
        boolean ok = check( tp.dotRowsWrittenInMemoryForTest() >= 0, when + ", scale " + scale + ": painted in memory" );
        final int rows = tp.dotRowsWrittenInMemoryForTest();
        final BufferedImage reference = paint( tp, scale, false, null );
        ok &= check( tp.dotRowsWrittenInMemoryForTest() == -1, when + ": precondition: the reference is not" );
        int ink = 0;
        for( int y = 0; y < reference.getHeight(); ++y ) {
            for( int x = 0; x < reference.getWidth(); ++x ) {
                ink += reference.getRGB( x, y ) != Color.WHITE.getRGB() ? 1 : 0;
            }
        }
        ok &= check( ink > 5000, when + ": precondition: a tree is shown (" + ink + " px)" );
        ok &= check( differing( memory, reference ) == 0, when + ", scale " + scale + ": " + differing( memory, reference )
                + " px differ from the paint made call by call" );
        paint( tp, scale, true, null );
        return ok & check( tp.dotRowsWrittenInMemoryForTest() == rows, when + ": a repaint writes the same rows" );
    }

    /** A repaint of a part of the view: that part as in the whole paint, the rest not touched. */
    private static boolean partial( final TreePanel tp, final String when ) {
        final Rectangle vr = tp.getVisibleRect();
        final Rectangle part = new Rectangle( vr.x + ( vr.width / 3 ), vr.y + ( vr.height / 4 ), vr.width / 3,
                                              vr.height / 2 );
        final BufferedImage some = paint( tp, 1, true, part );
        final BufferedImage whole = paint( tp, 1, false, null );
        int off = 0;
        int touched = 0;
        for( int y = 0; y < vr.height; ++y ) {
            for( int x = 0; x < vr.width; ++x ) {
                if ( part.contains( vr.x + x, vr.y + y ) ) {
                    off += some.getRGB( x, y ) != whole.getRGB( x, y ) ? 1 : 0;
                }
                else {
                    touched += some.getRGB( x, y ) != UNTOUCHED.getRGB() ? 1 : 0;
                }
            }
        }
        return check( ( off == 0 ) && ( touched == 0 ), when + ": a repaint of a part: " + off
                + " px of it differ from the whole paint, " + touched + " px outside it were touched" );
    }

    private static final Color UNTOUCHED = new Color( 255, 0, 254 );

    private static BufferedImage paint( final TreePanel tp, final int scale, final boolean memory, final Rectangle part ) {
        final Rectangle vr = tp.getVisibleRect();
        final BufferedImage img = new BufferedImage( vr.width * scale, vr.height * scale, BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = img.createGraphics();
        g.setColor( UNTOUCHED );
        g.fillRect( 0, 0, img.getWidth(), img.getHeight() );
        g.scale( scale, scale );
        g.translate( -vr.x, -vr.y );
        g.setClip( part == null ? vr : part );
        tp.setNoMemoryPaintForTest( !memory );
        tp.paintComponent( g );
        tp.setNoMemoryPaintForTest( false );
        g.dispose();
        return img;
    }

    private static int differing( final BufferedImage a, final BufferedImage b ) {
        int n = 0;
        for( int y = 0; y < a.getHeight(); ++y ) {
            for( int x = 0; x < a.getWidth(); ++x ) {
                n += a.getRGB( x, y ) != b.getRGB( x, y ) ? 1 : 0;
            }
        }
        return n;
    }

    private static Phylogeny tree() {
        final Phylogeny phy = new Phylogeny();
        phy.setRoot( grow( DEPTH, new int[ 1 ] ) );
        phy.setRooted( true );
        phy.externalNodesHaveChanged();
        return phy;
    }

    /** Varied branch lengths; a tip in four has no kind, one in five no amount. */
    private static PhylogenyNode grow( final int depth, final int[] counter ) {
        final PhylogenyNode n = new PhylogenyNode();
        final int k = counter[ 0 ]++;
        n.setDistanceToParent( 0.02 + ( ( k % 7 ) * 0.013 ) + ( ( k % 11 ) * 0.004 ) );
        if ( depth == 0 ) {
            n.setName( "tip_" + k );
            final PropertiesList pl = new PropertiesList();
            final int hash = ( k * 7919 ) % 10007;
            if ( ( hash % 4 ) != 0 ) {
                pl.addProperty( new Property( COLOR, "kind " + ( hash % 6 ), "", "xsd:string", AppliesTo.NODE ) );
            }
            if ( ( hash % 5 ) != 0 ) {
                pl.addProperty( new Property( SIZE, String.valueOf( 1 + ( hash % 40 ) ), "", "xsd:decimal", AppliesTo.NODE ) );
            }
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
            System.out.println( "  [MemoryPaintTest] " + what );
        }
        return ok;
    }
}
