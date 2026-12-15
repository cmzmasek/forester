// Tests for the two whole-tree-view shortcuts of the rectangular screen paint.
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
import java.awt.GraphicsEnvironment;
import java.awt.Graphics2D;
import java.awt.Rectangle;
import java.awt.image.BufferedImage;

import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.BranchColor;
import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.data.Property.AppliesTo;

/**
 * The whole-tree view of a large tree, on screen:
 * <ul>
 * <li>TIP DOTS (Color by): the colour of a tip is asked of the scheme once and remembered, and the disc is drawn
 * once per colour and copied -- the SAME pixels as asking and drawing every time, at 1x and 2x, following an edit
 * and another field; root top and bottom too (the copy drawn upright where the quarter turn puts the disc), at 1x,
 * 2x and 3x, whole tree and zoomed in; an export and a fractional scale draw every disc as a shape.</li>
 * <li>LEVEL OF DETAIL: with twenty or more tips to a pixel row a subtree thinner than a row is one line -- only
 * then, only on screen, never through a branch with a colour of its own, never with branch widths or support
 * colours shown; the picture keeps its extent and its ink stays where the full picture has ink.</li>
 * </ul>
 */
public final class LargeTreeDetailTest {

    private static final String FIELD = "data:group";
    private static final String OTHER = "data:host";
    private static final int    RED   = 0xD00000;

    public static void main( final String[] args ) {
        System.out.println( test() ? "LargeTreeDetail: OK." : "LargeTreeDetail: FAILED." );
        System.exit( 0 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        final boolean[] ok = { true };
        try {
            final Phylogeny phy = tree( 14 ); // 16,384 tips
            final MainFrame[] mf = new MainFrame[ 1 ];
            SwingUtilities.invokeAndWait( () -> {
                mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration(), "detail" );
                mf[ 0 ]._window.setSize( 1000, 700 );
                mf[ 0 ]._window.validate();
            } );
            Thread.sleep( 500 ); // the window's own first layout
            SwingUtilities.invokeAndWait( () -> {
                try {
                    final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                    final ControlPanel cp = mf[ 0 ].getMainPanel().getControlPanel();
                    tp.setPhylogenyGraphicsType( Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
                    tp.getOptions().setShowOverview( false );
                    tp.setOvOn( false );
                    tp.setColorByPropertyRef( FIELD );
                    mf[ 0 ].showWhole();
                    mf[ 0 ]._window.validate();
                    ok[ 0 ] &= check( tp.isColorByProperty(), "precondition: Color by is on" );
                    final int tips = phy.getNumberOfExternalNodes();
                    // ---------------- tip dots ----------------
                    tp.setNoLevelOfDetailForTest( true ); // one shortcut at a time
                    tp.dotWorkForTest();
                    paint( tp, 1 );
                    int[] work = tp.dotWorkForTest();
                    ok[ 0 ] &= check( ( work[ 0 ] == tips ) && ( work[ 1 ] == tips ), "the first whole-tree paint copies a dot "
                            + "for each of the " + tips + " tips and asks each colour once: " + work[ 0 ] + ", " + work[ 1 ] );
                    paint( tp, 1 );
                    work = tp.dotWorkForTest();
                    ok[ 0 ] &= check( ( work[ 0 ] == tips ) && ( work[ 1 ] == 0 ), "a repaint asks the scheme for no colour: asked "
                            + work[ 1 ] + " (dots copied " + work[ 0 ] + ")" );
                    ok[ 0 ] &= dotsMatch( tp, 1, "whole tree" );
                    ok[ 0 ] &= dotsMatch( tp, 2, "whole tree, 2x" );
                    // a fractional scale: no copy would land on whole pixels
                    tp.dotWorkForTest();
                    paint( tp, 1.5 );
                    ok[ 0 ] &= check( tp.dotWorkForTest()[ 0 ] == 0, "at 1.5x every dot is drawn as a shape" );
                    // without antialiasing (never the screen) a copy is not the drawn disc: shapes
                    paint( tp, 1, false );
                    ok[ 0 ] &= check( tp.dotWorkForTest()[ 0 ] == 0, "without antialiasing every dot is drawn as a shape" );
                    // an export draws shapes
                    final Rectangle vr = tp.getVisibleRect();
                    final BufferedImage export = new BufferedImage( vr.width, vr.height, BufferedImage.TYPE_INT_RGB );
                    final Graphics2D ge = export.createGraphics();
                    ge.setRenderingHints( tp.screenRenderingHintsForTest() ); // antialiased, as a copy needs
                    tp.dotWorkForTest();
                    tp.paintPhylogeny( ge, false, true, vr.width, vr.height, 0, 0 );
                    ge.dispose();
                    work = tp.dotWorkForTest();
                    ok[ 0 ] &= check( ink( export ) > 1000, "precondition: the export shows the tree" );
                    ok[ 0 ] &= check( work[ 0 ] == 0, "an export copies no dot image: " + work[ 0 ] );
                    // an edited value: the remembered colours follow
                    paint( tp, 1 );
                    for( final PhylogenyNode tip : phy.getExternalNodes() ) {
                        if ( ( tip.getId() % 3 ) == 0 ) {
                            tip.getNodeData().setProperties( properties( "d", "x" ) );
                        }
                    }
                    tp.setEdited( true );
                    ok[ 0 ] &= dotsMatch( tp, 1, "after an edit of the values" );
                    // another field
                    tp.setColorByPropertyRef( OTHER );
                    ok[ 0 ] &= dotsMatch( tp, 1, "coloured by another field" );
                    tp.setColorByPropertyRef( FIELD );
                    // zoomed in (dots apart, labels beside them)
                    for( int i = 0; ( i < 40 ) && ( tp.getYdistance() < 6 ); ++i ) {
                        cp.zoomInY( 1.5f );
                    }
                    mf[ 0 ]._window.validate();
                    ok[ 0 ] &= dotsMatch( tp, 1, "zoomed in" );
                    ok[ 0 ] &= dotsMatch( tp, 2, "zoomed in, 2x" );
                    // ---------------- tip dots, root top and bottom: copied upright where the turn puts them --------
                    for( final LayoutIcon.Kind kind : new LayoutIcon.Kind[] { LayoutIcon.Kind.ROOT_TOP,
                            LayoutIcon.Kind.ROOT_BOTTOM } ) {
                        final String name = ( kind == LayoutIcon.Kind.ROOT_TOP ) ? "root top" : "root bottom";
                        cp.getLayoutButton( kind ).doClick();
                        mf[ 0 ].showWhole();
                        mf[ 0 ]._window.validate();
                        ok[ 0 ] &= check( tp.isVerticalOrientation(), name + ": precondition: the orientation took" );
                        paint( tp, 1 );
                        tp.dotWorkForTest();
                        paint( tp, 1 );
                        work = tp.dotWorkForTest();
                        ok[ 0 ] &= check( work[ 0 ] == tips, name + ": the whole tree copies a dot for each of the " + tips
                                + " tips: " + work[ 0 ] );
                        ok[ 0 ] &= dotsMatch( tp, 1, name + ", whole tree" );
                        ok[ 0 ] &= dotsMatch( tp, 2, name + ", whole tree, 2x" );
                        ok[ 0 ] &= dotsMatch( tp, 3, name + ", whole tree, 3x" );
                        tp.dotWorkForTest();
                        paint( tp, 1.5 );
                        ok[ 0 ] &= check( tp.dotWorkForTest()[ 0 ] == 0, name + ": at 1.5x every dot is drawn as a shape" );
                        for( int i = 0; ( i < 40 ) && ( tp.getYdistance() < 6 ); ++i ) {
                            cp.zoomInY( 1.5f );
                        }
                        mf[ 0 ]._window.validate();
                        ok[ 0 ] &= check( tp.getYdistance() >= 6, name + ": precondition: zoomed in, tips "
                                + tp.getYdistance() + " px apart" );
                        ok[ 0 ] &= dotsMatch( tp, 1, name + ", zoomed in" );
                        ok[ 0 ] &= dotsMatch( tp, 2, name + ", zoomed in, 2x" );
                    }
                    cp.getLayoutButton( LayoutIcon.Kind.ROOT_LEFT ).doClick();
                    mf[ 0 ].showWhole();
                    mf[ 0 ]._window.validate();
                    ok[ 0 ] &= check( !tp.isVerticalOrientation(), "precondition: back at root left" );
                    for( int i = 0; ( i < 40 ) && ( tp.getYdistance() < 6 ); ++i ) { // zoomed in again, as before
                        cp.zoomInY( 1.5f );
                    }
                    mf[ 0 ]._window.validate();
                    // ---------------- level of detail ----------------
                    tp.setColorByPropertyRef( "" );
                    tp.setNoLevelOfDetailForTest( false );
                    paint( tp, 1 );
                    ok[ 0 ] &= check( tp.subtreesDrawnAsLinesForTest() == 0, "zoomed in, every branch is drawn: "
                            + tp.subtreesDrawnAsLinesForTest() + " subtrees as lines" );
                    mf[ 0 ].showWhole();
                    mf[ 0 ]._window.validate();
                    ok[ 0 ] &= check( ( 2 * tp.getYdistance() ) < TreePanel.LOD_MAX_ROW_SPACING, "precondition: the whole tree "
                            + "in view has its tips " + ( 2 * tp.getYdistance() ) + " px apart" );
                    final BufferedImage lod = paint( tp, 1 );
                    final int lines = tp.subtreesDrawnAsLinesForTest();
                    tp.setNoLevelOfDetailForTest( true );
                    final BufferedImage full = paint( tp, 1 );
                    ok[ 0 ] &= check( tp.subtreesDrawnAsLinesForTest() == 0, "the test's switch turns the level of detail off" );
                    tp.setNoLevelOfDetailForTest( false );
                    ok[ 0 ] &= check( ( lines > 100 ) && ( lines < ( tips / 8 ) ), "the whole tree in view draws subtrees as "
                            + "lines, far fewer than it has tips: " + lines );
                    ok[ 0 ] &= check( !same( lod, full ), "precondition: the level of detail changes the picture" );
                    final int[] a = inkBox( full ), b = inkBox( lod );
                    ok[ 0 ] &= check( ( Math.abs( a[ 0 ] - b[ 0 ] ) <= 1 ) && ( Math.abs( a[ 1 ] - b[ 1 ] ) <= 1 )
                            && ( Math.abs( a[ 2 ] - b[ 2 ] ) <= 1 ) && ( Math.abs( a[ 3 ] - b[ 3 ] ) <= 1 ), "the picture keeps its "
                            + "extent: " + java.util.Arrays.toString( a ) + " against " + java.util.Arrays.toString( b ) );
                    final int stray = inkAwayFrom( lod, full );
                    ok[ 0 ] &= check( stray == 0, "every inked pixel of the simplified picture is at or beside ink of the full "
                            + "one: " + stray + " are not" );
                    final int lost = inkAwayFrom( full, lod );
                    ok[ 0 ] &= check( ( lost * 50 ) < ink( full ), "and it loses little: " + lost + " of " + ink( full )
                            + " inked pixels of the full picture have no ink at or beside them" );
                    // an export draws every branch, however dense
                    final Rectangle evr = tp.getVisibleRect();
                    final BufferedImage dense_export = new BufferedImage( evr.width, evr.height, BufferedImage.TYPE_INT_RGB );
                    final Graphics2D gd = dense_export.createGraphics();
                    tp.paintPhylogeny( gd, false, true, evr.width, evr.height, 0, 0 );
                    gd.dispose();
                    ok[ 0 ] &= check( ink( dense_export ) > 1000, "precondition: the export shows the tree" );
                    ok[ 0 ] &= check( tp.subtreesDrawnAsLinesForTest() == 0, "an export draws every branch: "
                            + tp.subtreesDrawnAsLinesForTest() + " subtrees as lines" );
                    paint( tp, 1 );
                    ok[ 0 ] &= check( tp.subtreesDrawnAsLinesForTest() == lines, "the screen after the export: " + lines
                            + " lines again, got " + tp.subtreesDrawnAsLinesForTest() );
                    // not while long branches are drawn broken (a break mark sits on a branch)
                    tp.getOptions().setBreakLongBranches( true );
                    ok[ 0 ] &= check( tp.breakLongBranchesActive(), "precondition: long branches are being broken" );
                    paint( tp, 1 );
                    ok[ 0 ] &= check( tp.subtreesDrawnAsLinesForTest() == 0, "with long branches broken every branch is drawn" );
                    tp.getOptions().setBreakLongBranches( false );
                    paint( tp, 1 );
                    ok[ 0 ] &= check( tp.subtreesDrawnAsLinesForTest() == lines, "...and as lines again without" );
                    // just above the density: branch by branch, the same pixels
                    while ( ( 2 * tp.getYdistance() ) < TreePanel.LOD_MAX_ROW_SPACING ) {
                        cp.zoomInY( 1.1f );
                    }
                    mf[ 0 ]._window.validate();
                    final BufferedImage above = paint( tp, 1 );
                    ok[ 0 ] &= check( tp.subtreesDrawnAsLinesForTest() == 0, "with the tips " + ( 2 * tp.getYdistance() )
                            + " px apart every branch is drawn: " + tp.subtreesDrawnAsLinesForTest() + " subtrees as lines" );
                    tp.setNoLevelOfDetailForTest( true );
                    ok[ 0 ] &= check( same( above, paint( tp, 1 ) ), "...and the picture is the one without the shortcut" );
                    tp.setNoLevelOfDetailForTest( false );
                    mf[ 0 ].showWhole();
                    mf[ 0 ]._window.validate();
                    // not with branch widths or support colours shown
                    cp.setCheckbox( DisplayOption.WIDTH_BRANCHES, true );
                    paint( tp, 1 );
                    ok[ 0 ] &= check( tp.subtreesDrawnAsLinesForTest() == 0, "with branch widths shown every branch is drawn" );
                    cp.setCheckbox( DisplayOption.WIDTH_BRANCHES, false );
                    tp.getOptions().setSupportVisualization( Options.SUPPORT_VISUALIZATION.COLOR_BRANCHES );
                    paint( tp, 1 );
                    ok[ 0 ] &= check( tp.subtreesDrawnAsLinesForTest() == 0, "with support as branch colour every branch is drawn" );
                    tp.getOptions().setSupportVisualization( Options.SUPPORT_VISUALIZATION.NONE );
                    paint( tp, 1 );
                    ok[ 0 ] &= check( tp.subtreesDrawnAsLinesForTest() == lines, "...and as lines again without them: "
                            + tp.subtreesDrawnAsLinesForTest() + " against " + lines );
                    // a branch with a colour of its own is never folded into a line
                    int k = 0;
                    for( final PhylogenyNode tip : phy.getExternalNodes() ) {
                        if ( ( k++ % 53 ) == 5 ) {
                            tip.getBranchData().setBranchColor( new BranchColor( new Color( RED ) ) );
                        }
                    }
                    tp.setEdited( true );
                    final BufferedImage lod_red = paint( tp, 1 );
                    final int lines_red = tp.subtreesDrawnAsLinesForTest();
                    tp.setNoLevelOfDetailForTest( true );
                    final BufferedImage full_red = paint( tp, 1 );
                    tp.setNoLevelOfDetailForTest( false );
                    final int red_full = reddish( full_red ), red_lod = reddish( lod_red );
                    ok[ 0 ] &= check( ( red_full > 50 ) && ( lines_red > 100 ), "precondition: coloured tip branches show ("
                            + red_full + " px) and the level of detail is still at work (" + lines_red + " lines)" );
                    ok[ 0 ] &= check( ( red_lod * 10 ) >= ( red_full * 9 ), "coloured branches stay: " + red_lod + " px against "
                            + red_full + " in the full picture" );
                    cp.setCheckbox( DisplayOption.USE_STYLE, false );
                    paint( tp, 1 );
                    ok[ 0 ] &= check( tp.subtreesDrawnAsLinesForTest() == lines, "with branch colours switched off they hold no "
                            + "subtree back: " + tp.subtreesDrawnAsLinesForTest() + " lines against " + lines );
                    cp.setCheckbox( DisplayOption.USE_STYLE, true );
                    // not while a copied subtree is held: its branches wear the clipboard's highlight
                    PhylogenyNode clade = phy.getFirstExternalNode().getParent().getParent();
                    tp.runNodeMenuEntry( NodeMenuEntry.COPY_SUBTREE, clade );
                    paint( tp, 1 );
                    ok[ 0 ] &= check( tp.subtreesDrawnAsLinesForTest() == 0, "with a copied subtree held every branch is drawn: "
                            + tp.subtreesDrawnAsLinesForTest() + " subtrees as lines" );
                }
                catch ( final Exception e ) {
                    e.printStackTrace();
                    ok[ 0 ] = false;
                }
                finally {
                    mf[ 0 ].dispose();
                }
            } );
        }
        catch ( final Exception e ) {
            e.printStackTrace();
            return false;
        }
        return ok[ 0 ];
    }

    /** The paint that copies dot images and remembers colours, painted FIRST, equals the one that does neither. */
    private static boolean dotsMatch( final TreePanel tp, final double scale, final String when ) {
        final BufferedImage first = paint( tp, scale );
        tp.dotWorkForTest();
        final BufferedImage fast = paint( tp, scale );
        final int copied = tp.dotWorkForTest()[ 0 ];
        tp.setNoDotImagesForTest( true );
        final BufferedImage reference = paint( tp, scale );
        final int[] work = tp.dotWorkForTest();
        tp.setNoDotImagesForTest( false );
        boolean ok = check( copied > 0, when + ": precondition: dots were copied from images" );
        ok &= check( ( work[ 0 ] == 0 ) && ( work[ 1 ] > 0 ), when + ": precondition: the reference draws shapes and asks "
                + "every colour (" + work[ 0 ] + ", " + work[ 1 ] + ")" );
        ok &= check( ink( reference ) > 1000, when + ": precondition: the reference shows a tree" );
        ok &= check( same( fast, reference ), when + ": copied dots and remembered colours must give the pixels of drawing "
                + "and asking every time (" + differing( fast, reference ) + " px differ; the first paint in this state "
                + "and the second differ by " + differing( first, fast ) + ")" );
        return ok;
    }

    private static PropertiesList properties( final String group, final String host ) {
        final PropertiesList pm = new PropertiesList();
        pm.addProperty( new Property( FIELD, group, "", "xsd:string", AppliesTo.NODE ) );
        pm.addProperty( new Property( OTHER, host, "", "xsd:string", AppliesTo.NODE ) );
        return pm;
    }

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
        n.setDistanceToParent( 0.02 + ( ( k % 7 ) * 0.013 ) + ( ( k % 11 ) * 0.004 ) );
        if ( depth == 0 ) {
            n.setName( "tip_" + k );
            n.getNodeData().setProperties( properties( String.valueOf( (char) ( 'a' + ( ( k / 5 ) % 4 ) ) ),
                                                       String.valueOf( (char) ( 'p' + ( k % 3 ) ) ) ) );
            return n;
        }
        n.addAsChild( grow( depth - 1, counter ) );
        n.addAsChild( grow( depth - 1, counter ) );
        return n;
    }

    /** What paintComponent paints -- the viewport, clipped to it -- at a device scale. */
    private static BufferedImage paint( final TreePanel tp, final double scale ) {
        return paint( tp, scale, true );
    }

    private static BufferedImage paint( final TreePanel tp, final double scale, final boolean screen_hints ) {
        final Rectangle vr = tp.getVisibleRect();
        final BufferedImage img = new BufferedImage( (int) Math.ceil( vr.width * scale ), (int) Math.ceil( vr.height * scale ),
                                                     BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = img.createGraphics();
        if ( screen_hints ) {
            g.setRenderingHints( tp.screenRenderingHintsForTest() ); // as paintComponent does: antialiased
        }
        g.scale( scale, scale );
        g.translate( -vr.x, -vr.y );
        g.setClip( vr );
        tp.paintPhylogeny( g, false, false, 0, 0, 0, 0 );
        g.dispose();
        return img;
    }

    private static boolean same( final BufferedImage a, final BufferedImage b ) {
        if ( ( a.getWidth() != b.getWidth() ) || ( a.getHeight() != b.getHeight() ) ) {
            return false;
        }
        for( int x = 0; x < a.getWidth(); ++x ) {
            for( int y = 0; y < a.getHeight(); ++y ) {
                if ( a.getRGB( x, y ) != b.getRGB( x, y ) ) {
                    return false;
                }
            }
        }
        return true;
    }

    private static int differing( final BufferedImage a, final BufferedImage b ) {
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
                for( int dx = -1; ( dx <= 1 ) && !near; ++dx ) {
                    for( int dy = -1; ( dy <= 1 ) && !near; ++dy ) {
                        final int u = x + dx, v = y + dy;
                        near = ( u >= 0 ) && ( v >= 0 ) && ( u < b.getWidth() ) && ( v < b.getHeight() ) && isInk( b, u, v );
                    }
                }
                if ( !near ) {
                    ++n;
                }
            }
        }
        return n;
    }

    private static int reddish( final BufferedImage img ) {
        int n = 0;
        for( int x = 0; x < img.getWidth(); ++x ) {
            for( int y = 0; y < img.getHeight(); ++y ) {
                final int p = img.getRGB( x, y );
                final int r = ( p >> 16 ) & 0xFF, g = ( p >> 8 ) & 0xFF, b = p & 0xFF;
                if ( ( r > ( g + 50 ) ) && ( r > ( b + 50 ) ) ) { // red, pure or blended with the black beside it
                    ++n;
                }
            }
        }
        return n;
    }

    private static boolean check( final boolean condition, final String message ) {
        if ( !condition ) {
            System.out.println( "  [LargeTreeDetailTest] " + message );
        }
        return condition;
    }
}
