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
import java.awt.Point;
import java.awt.Rectangle;
import java.awt.image.BufferedImage;
import java.util.ArrayDeque;
import java.util.Collections;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;

import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;

/**
 * The overview's level of detail (Christian, 2026-12-15): where the tips are packed tighter than
 * {@link TreePanel#LOD_MAX_ROW_SPACING}, a subtree thinner than a pixel is drawn as one line, in the root-left miniature
 * and in the root-top / root-bottom overview. Asked of balanced trees with lengths in [1, 2) -- 8,192 tips (dense:
 * 0.01 px a tip in the 80 px box) and 512 (sparse: 0.16 px) -- each in a window zoomed in until the overview shows:
 * <ul>
 * <li>dense: subtrees ARE drawn as lines, far fewer than the nodes, and what is drawn (branches one by one, and
 * lines) is under a tenth of the tree -- the cost; sparse: none, and the picture is the same pixels with the level of
 * detail switched off;</li>
 * <li>each line runs from its subtree's root, on its row, to the deepest x in the subtree as the test finds it by its
 * own walk (a collapsed clade stands for what is under it, whose positions are stale), and the subtree is under a pixel
 * across while its parent's is not; no line lies inside another's subtree;</li>
 * <li>against the branch by branch reference: no pixel outside the overview changes; root left, the miniature's ink
 * reaches as far left and right on every pixel row (within a row and a pixel), the fixture's branches all longer than
 * the 2 px the miniature leaves out;</li>
 * <li>a found node inside a subtree drawn as a line keeps its mark; a collapsed clade under the deepest tip moves the
 * line's end to what is still laid out;</li>
 * <li>where every subtree thin enough for a line is 2 px or shorter (the six outer levels 0.02 long), nothing is
 * drawn for them, as branch by branch: the same pixels;</li>
 * <li>root top, zoomed across the tips only (the overview's two scales then differ): the overview's own ink (what differs from the same paint without it) reaches as far, column by column;
 * and in both, the overview is as dark as drawn branch by branch: half-pixel lines a pixel apart, or bars meeting
 * mid-pixel, came out pale.</li>
 * </ul>
 * Headful; a green no-op when headless.
 */
public final class OverviewLevelOfDetailTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "OverviewLevelOfDetail: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        final boolean[] ok = { true };
        rootLeft( ok, true );
        rootLeft( ok, false );
        rootLeftShortSubtrees( ok );
        rootTop( ok, true );
        rootTop( ok, false );
        return ok[ 0 ];
    }

    /** A balanced binary tree of 2^levels tips, every branch 1 to 2 long. */
    static Phylogeny balanced( final int levels, final long seed ) {
        return balanced( levels, seed, levels );
    }

    /** As {@link #balanced(int, long)}, but from level {@code tiny_from} on every branch is 0.02 long. */
    static Phylogeny balanced( final int levels, final long seed, final int tiny_from ) {
        final Random r = new Random( seed );
        final PhylogenyNode root = new PhylogenyNode();
        ArrayDeque<PhylogenyNode> level = new ArrayDeque<>();
        level.add( root );
        int tip = 0;
        for( int l = 0; l < levels; ++l ) {
            final ArrayDeque<PhylogenyNode> next = new ArrayDeque<>();
            for( final PhylogenyNode n : level ) {
                for( int k = 0; k < 2; ++k ) {
                    final PhylogenyNode c = new PhylogenyNode();
                    c.setDistanceToParent( ( l >= tiny_from ) ? 0.02 : ( 1 + r.nextDouble() ) );
                    if ( l == ( levels - 1 ) ) {
                        c.setName( "t" + ( ++tip ) );
                    }
                    n.addAsChild( c );
                    next.add( c );
                }
            }
            level = next;
        }
        final Phylogeny p = new Phylogeny();
        p.setRoot( root );
        p.setRooted( true );
        p.setName( "balanced " + ( 1 << levels ) );
        return p;
    }

    private interface Body {

        void run( MainFrame frame, TreePanel tp ) throws Exception;
    }

    /** The tree in a window as File > Open shows it, zoomed in until the overview shows, then {@code body}. */
    private static void withTree( final boolean[] ok, final String what, final Phylogeny phy, final boolean top,
                                  final Body body ) {
        try {
            final MainFrame[] mf = new MainFrame[ 1 ];
            SwingUtilities.invokeAndWait( () -> mf[ 0 ] = MainFrameApplication
                    .createInstance( new Phylogeny[] {}, new Configuration(), "overviewlod" ) );
            SwingUtilities.invokeAndWait( () -> {
                final MainFrame frame = mf[ 0 ];
                try {
                    frame._window.setSize( 1000, 800 );
                    AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { phy }, phy.getName(), null, frame.getConfiguration(),
                                                   frame.getMainPanel() );
                    frame._window.validate();
                    final TreePanel tp = frame.getMainPanel().getCurrentTreePanel();
                    if ( top ) {
                        tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_TOP );
                    }
                    frame.showWhole();
                    // across the tips only: in root top the panel then grows along one screen axis, so the overview's
                    // scale across the tips differs from its scale along the depth (the level of detail must take the
                    // right one)
                    for( int i = 0; ( i < 30 ) && !tp.isOvOn(); ++i ) {
                        tp.getControlPanel().zoomInY( 1.5f );
                        tp.getControlPanel().displayedViewChanged();
                    }
                    for( int i = 0; i < 2; ++i ) { // the overview is on at once; two steps more part the scales
                        tp.getControlPanel().zoomInY( 1.5f );
                        tp.getControlPanel().displayedViewChanged();
                    }
                    frame._window.validate();
                    if ( !tp.getOptions().isShowOverview() || !tp.isOvOn() ) {
                        fail( ok, what + ": the fixture needs the overview shown" );
                        return;
                    }
                    if ( top != tp.isVerticalOrientation() ) {
                        fail( ok, what + ": the orientation did not take" );
                        return;
                    }
                    if ( top ) {
                        final Rectangle area = tp.overviewAreaForTest();
                        final double sx = ( area.width - 40.0 ) / tp.getWidth(), sy = ( area.height - 40.0 ) / tp.getHeight();
                        if ( ( Math.max( sx, sy ) / Math.min( sx, sy ) ) < 2 ) {
                            fail( ok, what + ": fixture: the overview's two scales must differ (" + sx + ", " + sy + ")" );
                            return;
                        }
                    }
                    body.run( frame, tp );
                }
                catch ( final Throwable e ) {
                    e.printStackTrace();
                    fail( ok, what + ": unexpected " + e );
                }
                finally {
                    frame.dispose();
                }
            } );
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            ok[ 0 ] = TestFail.here();
        }
    }

    /** The panel as the screen shows it: its visible part, painted. */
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

    private static void rootLeft( final boolean[] ok, final boolean dense ) {
        final String what = "root left, " + ( dense ? "8,192 tips" : "512 tips" );
        withTree( ok, what, balanced( dense ? 13 : 9, 20261215L ), false, ( frame, tp ) -> {
            tp.setRecordOverviewLinesForTest( true );
            tp.setNoOverviewLevelOfDetailForTest( true );
            final BufferedImage ref = paint( tp );
            final BufferedImage ref_ov = copy( tp.overviewImageForTest() );
            tp.setNoOverviewLevelOfDetailForTest( false );
            final BufferedImage lod = paint( tp );
            final BufferedImage lod_ov = copy( tp.overviewImageForTest() );
            final int lines = tp.overviewSubtreesAsLinesForTest();
            if ( ( ref_ov == null ) || ( lod_ov == null ) ) {
                fail( ok, what + ": the miniature was not drawn into its image" );
                return;
            }
            if ( !dense ) {
                if ( lines != 0 ) {
                    fail( ok, what + ": a sparse tree must be drawn branch by branch, yet " + lines + " lines" );
                }
                if ( !samePixels( ref, lod ) || !samePixels( ref_ov, lod_ov ) ) {
                    fail( ok, what + ": a sparse tree must draw the same pixels as before" );
                }
                return;
            }
            final PhylogenyNode[] pre = tp.nodesInPreorderForTest();
            if ( ( lines == 0 ) || ( lines > ( pre.length / 20 ) ) ) {
                fail( ok, what + ": expected subtrees drawn as lines, far fewer than the " + pre.length + " nodes; got "
                        + lines );
                return;
            }
            // the cost: what is drawn, branch by branch or as a line, is a small part of the tree (drawn whole: 16,383)
            final int drawn = tp.overviewBranchesDrawnForTest() + lines;
            if ( drawn > ( pre.length / 10 ) ) {
                fail( ok, what + ": " + drawn + " branches and lines drawn for " + pre.length + " nodes" );
            }
            // the fixture: every branch of the miniature longer than the 2 px it leaves out, so the reference draws all
            for( final PhylogenyNode n : pre ) {
                if ( !n.isRoot() && !( ( n.getXSecondary() - n.getParent().getXSecondary() ) > 2.05f ) ) {
                    fail( ok, what + ": fixture: a miniature branch of " + ( n.getXSecondary() - n.getParent().getXSecondary() )
                            + " px (all must be over 2)" );
                    return;
                }
            }
            linesAreTheSubtrees( ok, what, tp, true );
            if ( !onlyInside( ok, what, ref, lod, tp ) ) {
                return;
            }
            sameReach( ok, what, alphaInk( ref_ov ), alphaInk( lod_ov ), false );
            asDark( ok, what, ref_ov, lod_ov );
            foundMarkInsideALine( ok, what, tp );
            collapsedCladeEndsTheLine( ok, what, tp, true );
        } );
    }

    /** The deliberate non-behaviour: where every subtree thin enough for a line is 2 px or shorter, as the miniature
     *  drawn branch by branch leaves out every such branch, no line is drawn either -- the same pixels. */
    private static void rootLeftShortSubtrees( final boolean[] ok ) {
        final String what = "root left, 8,192 tips, the six outer levels 0.02 long";
        withTree( ok, what, balanced( 13, 20261217L, 7 ), false, ( frame, tp ) -> {
            tp.setRecordOverviewLinesForTest( true );
            tp.setNoOverviewLevelOfDetailForTest( true );
            paint( tp );
            final BufferedImage ref_ov = copy( tp.overviewImageForTest() );
            tp.setNoOverviewLevelOfDetailForTest( false );
            paint( tp );
            final BufferedImage lod_ov = copy( tp.overviewImageForTest() );
            final List<float[]> lines = tp.overviewLinesForTest();
            if ( ( ref_ov == null ) || ( lod_ov == null ) || lines.isEmpty() ) {
                fail( ok, what + ": fixture: the miniature must be drawn, with subtrees taken as lines" );
                return;
            }
            for( final float[] l : lines ) {
                if ( !( ( l[ 3 ] - l[ 1 ] ) <= 2 ) ) {
                    fail( ok, what + ": fixture: a subtree taken as a line is " + ( l[ 3 ] - l[ 1 ] ) + " px long" );
                    return;
                }
            }
            if ( !samePixels( ref_ov, lod_ov ) ) {
                fail( ok, what + ": subtrees 2 px or shorter must be left out, as branch by branch" );
            }
        } );
    }

    private static void rootTop( final boolean[] ok, final boolean dense ) {
        final String what = "root top, " + ( dense ? "8,192 tips" : "512 tips" );
        withTree( ok, what, balanced( dense ? 13 : 9, 20261216L ), true, ( frame, tp ) -> {
            tp.setRecordOverviewLinesForTest( true );
            tp.getOptions().setShowOverview( false );
            final BufferedImage base = paint( tp );
            tp.getOptions().setShowOverview( true );
            tp.setNoOverviewLevelOfDetailForTest( true );
            final BufferedImage ref = paint( tp );
            tp.setNoOverviewLevelOfDetailForTest( false );
            final BufferedImage lod = paint( tp );
            final int lines = tp.overviewSubtreesAsLinesForTest();
            if ( !dense ) {
                if ( lines != 0 ) {
                    fail( ok, what + ": a sparse tree must be drawn branch by branch, yet " + lines + " lines" );
                }
                if ( !samePixels( ref, lod ) ) {
                    fail( ok, what + ": a sparse tree must draw the same pixels as before" );
                }
                return;
            }
            final PhylogenyNode[] pre = tp.nodesInPreorderForTest();
            if ( ( lines == 0 ) || ( lines > ( pre.length / 20 ) ) ) {
                fail( ok, what + ": expected subtrees drawn as lines, far fewer than the " + pre.length + " nodes; got "
                        + lines );
                return;
            }
            // the cost: what is drawn, branch by branch or as a line, is a small part of the tree (drawn whole: 16,383)
            final int drawn = tp.overviewBranchesDrawnForTest() + lines;
            if ( drawn > ( pre.length / 10 ) ) {
                fail( ok, what + ": " + drawn + " branches and lines drawn for " + pre.length + " nodes" );
            }
            linesAreTheSubtrees( ok, what, tp, false );
            if ( onlyInside( ok, what, ref, lod, tp ) ) {
                // the overview's own ink: what differs from the same paint without it; root top lays the tips out
                // across the columns, so each column is matched
                sameReach( ok, what, differs( base, ref, tp ), differs( base, lod, tp ), true );
                asDark( ok, what, base, ref, lod, tp );
            }
            collapsedCladeEndsTheLine( ok, what, tp, false );
        } );
    }

    private static float x( final PhylogenyNode n, final boolean miniature ) {
        return miniature ? n.getXSecondary() : n.getXcoord();
    }

    private static float y( final PhylogenyNode n, final boolean miniature ) {
        return miniature ? n.getYSecondary() : n.getYcoord();
    }

    /** The nodes laid out in {@code n}'s subtree: under a collapsed node nothing is. */
    private static List<PhylogenyNode> laidOut( final PhylogenyNode n ) {
        final List<PhylogenyNode> out = new java.util.ArrayList<>();
        final ArrayDeque<PhylogenyNode> st = new ArrayDeque<>();
        st.push( n );
        while ( !st.isEmpty() ) {
            final PhylogenyNode m = st.pop();
            out.add( m );
            if ( !m.isCollapse() ) {
                for( int i = 0; i < m.getNumberOfDescendants(); ++i ) {
                    st.push( m.getChildNode( i ) );
                }
            }
        }
        return out;
    }

    private static float deepestX( final PhylogenyNode n, final boolean miniature ) {
        float m = -Float.MAX_VALUE;
        for( final PhylogenyNode d : laidOut( n ) ) {
            m = Math.max( m, x( d, miniature ) );
        }
        return m;
    }

    /** How far the subtree's tips spread across the tips, in overview pixels. */
    private static double across( final PhylogenyNode n, final boolean miniature, final double to_px ) {
        float lo = Float.MAX_VALUE, hi = -Float.MAX_VALUE;
        for( final PhylogenyNode d : laidOut( n ) ) {
            if ( d.isExternal() || d.isCollapse() ) {
                lo = Math.min( lo, y( d, miniature ) );
                hi = Math.max( hi, y( d, miniature ) );
            }
        }
        return ( hi - lo ) * to_px;
    }

    /** Every recorded line: from its node, on its row, to the deepest x the walk finds; a subtree under a pixel across
     *  whose parent's is not (within a few tips' spacing: a collapsed clade weighs more than one tip); none inside
     *  another's subtree. */
    private static void linesAreTheSubtrees( final boolean[] ok, final String what, final TreePanel tp,
                                             final boolean miniature ) {
        final PhylogenyNode[] pre = tp.nodesInPreorderForTest();
        final List<float[]> lines = tp.overviewLinesForTest();
        // overview pixels per unit across the tips: 1 in the miniature; the overview's share of the panel in root top
        final double to_px = miniature ? 1.0 : ( ( double ) tp.ovMaxWidthForTest() / tp.getWidth() );
        // one tip's spacing, measured
        double spacing = Double.MAX_VALUE;
        PhylogenyNode prev = null;
        for( final PhylogenyNode n : pre ) {
            if ( n.isExternal() ) {
                if ( prev != null ) {
                    spacing = Math.min( spacing, Math.abs( y( n, miniature ) - y( prev, miniature ) ) * to_px );
                }
                prev = n;
            }
        }
        final Map<PhylogenyNode, Boolean> as_line = new IdentityHashMap<>();
        for( final float[] l : lines ) {
            as_line.put( pre[ ( int ) l[ 0 ] ], Boolean.TRUE );
        }
        int bad = 0;
        for( final float[] l : lines ) {
            final PhylogenyNode n = pre[ ( int ) l[ 0 ] ];
            String why = null;
            if ( ( l[ 1 ] != x( n, miniature ) ) || ( l[ 2 ] != y( n, miniature ) ) ) {
                why = "does not start at its node";
            }
            else if ( l[ 3 ] != deepestX( n, miniature ) ) {
                why = "ends at " + l[ 3 ] + ", the deepest x in its subtree is " + deepestX( n, miniature );
            }
            else if ( !( across( n, miniature, to_px ) < 1.0 ) ) {
                why = "stands for a subtree " + across( n, miniature, to_px ) + " px across";
            }
            else if ( !n.isRoot() && !( across( n.getParent(), miniature, to_px ) >= ( 1.0 - ( 4 * spacing ) ) ) ) {
                why = "is a subtree of one only " + across( n.getParent(), miniature, to_px ) + " px across";
            }
            else {
                for( PhylogenyNode a = n.getParent(); a != null; a = a.getParent() ) {
                    if ( as_line.containsKey( a ) ) {
                        why = "lies inside another line's subtree";
                        break;
                    }
                }
            }
            if ( ( why != null ) && ( bad++ < 3 ) ) {
                fail( ok, what + ": the line of node #" + ( int ) l[ 0 ] + " " + why );
            }
        }
    }

    /** No pixel outside the overview changes; some inside do. */
    private static boolean onlyInside( final boolean[] ok, final String what, final BufferedImage ref,
                                       final BufferedImage lod, final TreePanel tp ) {
        final Rectangle vr = tp.getVisibleRect();
        final Rectangle area = tp.overviewAreaForTest();
        int inside = 0, outside = 0;
        for( int y = 0; y < ref.getHeight(); ++y ) {
            for( int x = 0; x < ref.getWidth(); ++x ) {
                if ( ref.getRGB( x, y ) != lod.getRGB( x, y ) ) {
                    if ( area.contains( x + vr.x, y + vr.y ) ) {
                        ++inside;
                    }
                    else {
                        ++outside;
                    }
                }
            }
        }
        if ( outside > 0 ) {
            fail( ok, what + ": " + outside + " pixels outside the overview changed" );
        }
        if ( inside == 0 ) {
            fail( ok, what + ": the level of detail changed nothing in the overview" );
        }
        return ( outside == 0 ) && ( inside > 0 );
    }

    /** The ink of each pixel row (root left) or column (root top: the tips lie across the columns) of either overview
     *  is matched in the other within a row, reaching as far within a pixel -- both ways, so a line too short and a
     *  line too long both show. (A line lies on its root's row, the subtree's tips up to a row away; a window of rows
     *  taken alike in both would meet a tip at its edge whose line lies one row outside.) */
    private static void sameReach( final boolean[] ok, final String what, final boolean[][] ref, final boolean[][] lod,
                                   final boolean by_column ) {
        final boolean[][] a = by_column ? transpose( ref ) : ref;
        final boolean[][] b = by_column ? transpose( lod ) : lod;
        final String unit = by_column ? "column" : "row";
        final int[] bad = { 0 };
        int lines = 0;
        for( int y = 0; y < a.length; ++y ) {
            if ( reach( a, y, 0 ) != null ) {
                ++lines;
            }
            matched( ok, what + ": " + unit + " " + y, bad, y, a, b, "drawn branch by branch", "with the lines" );
            matched( ok, what + ": " + unit + " " + y, bad, y, b, a, "with the lines", "drawn branch by branch" );
        }
        if ( lines < 40 ) {
            fail( ok, what + ": only " + lines + " " + unit + "s of the overview have ink" );
        }
    }

    /** Line {@code y} of {@code a} against lines y-1 .. y+1 of {@code b}. */
    private static void matched( final boolean[] ok, final String what, final int[] bad, final int y,
                                 final boolean[][] a, final boolean[][] b, final String a_is, final String b_is ) {
        final int[] r = reach( a, y, 0 );
        if ( r == null ) {
            return;
        }
        final int[] near = reach( b, y, 1 );
        String why = null;
        if ( near == null ) {
            why = "has ink " + a_is + ", none within one " + b_is;
        }
        else if ( ( r[ 1 ] > ( near[ 1 ] + 1 ) ) || ( r[ 0 ] < ( near[ 0 ] - 1 ) ) ) {
            why = "reaches " + r[ 0 ] + ".." + r[ 1 ] + " " + a_is + ", within one only " + near[ 0 ] + ".." + near[ 1 ]
                    + " " + b_is;
        }
        if ( ( why != null ) && ( bad[ 0 ]++ < 3 ) ) {
            fail( ok, what + " " + why );
        }
    }

    /** {first, last} inked position on lines y-w .. y+w, or null. */
    private static int[] reach( final boolean[][] ink, final int y, final int w ) {
        int lo = Integer.MAX_VALUE, hi = -1;
        for( int yy = Math.max( 0, y - w ); yy <= Math.min( ink.length - 1, y + w ); ++yy ) {
            for( int x = 0; x < ink[ yy ].length; ++x ) {
                if ( ink[ yy ][ x ] ) {
                    lo = Math.min( lo, x );
                    hi = Math.max( hi, x );
                }
            }
        }
        return ( hi < 0 ) ? null : new int[] { lo, hi };
    }

    /** [row][column]: any ink in the miniature's image. */
    private static boolean[][] alphaInk( final BufferedImage img ) {
        final boolean[][] ink = new boolean[ img.getHeight() ][ img.getWidth() ];
        for( int y = 0; y < img.getHeight(); ++y ) {
            for( int x = 0; x < img.getWidth(); ++x ) {
                ink[ y ][ x ] = ( img.getRGB( x, y ) >>> 24 ) > 0;
            }
        }
        return ink;
    }

    /** [row][column] over the overview's area: where {@code img} differs from {@code base}, the same paint without the
     *  overview. */
    private static boolean[][] differs( final BufferedImage base, final BufferedImage img, final TreePanel tp ) {
        final Rectangle vr = tp.getVisibleRect();
        final Rectangle area = tp.overviewAreaForTest().intersection( vr );
        final boolean[][] ink = new boolean[ area.height ][ area.width ];
        for( int y = 0; y < area.height; ++y ) {
            for( int x = 0; x < area.width; ++x ) {
                final int px = ( area.x - vr.x ) + x, py = ( area.y - vr.y ) + y;
                ink[ y ][ x ] = base.getRGB( px, py ) != img.getRGB( px, py );
            }
        }
        return ink;
    }

    private static boolean[][] transpose( final boolean[][] m ) {
        final boolean[][] t = new boolean[ ( m.length == 0 ) ? 0 : m[ 0 ].length ][ m.length ];
        for( int y = 0; y < m.length; ++y ) {
            for( int x = 0; x < m[ y ].length; ++x ) {
                t[ x ][ y ] = m[ y ][ x ];
            }
        }
        return t;
    }

    /** Root left: the miniature is as dark where the reference has ink as the reference is -- the mean opacity over the
     *  reference's inked pixels. Half-pixel lines a pixel apart, or bars that meet mid-pixel and seam, came out pale. */
    private static void asDark( final boolean[] ok, final String what, final BufferedImage ref, final BufferedImage lod ) {
        double a = 0, b = 0;
        int n = 0;
        for( int y = 0; y < ref.getHeight(); ++y ) {
            for( int x = 0; x < ref.getWidth(); ++x ) {
                final int r = ref.getRGB( x, y ) >>> 24;
                if ( r > 0 ) {
                    a += r;
                    b += lod.getRGB( x, y ) >>> 24;
                    ++n;
                }
            }
        }
        final double ratio = ( n == 0 ) ? 0 : ( b / a );
        if ( !( ratio >= DARK_ENOUGH ) ) {
            fail( ok, what + ": the miniature is paler than drawn branch by branch (opacity " + ratio + " of it)" );
        }
    }

    /** Root top: as dark -- the summed difference from the paint without the overview, over the overview's area. */
    private static void asDark( final boolean[] ok, final String what, final BufferedImage base, final BufferedImage ref,
                                final BufferedImage lod, final TreePanel tp ) {
        final Rectangle vr = tp.getVisibleRect();
        final Rectangle area = tp.overviewAreaForTest().intersection( vr );
        double a = 0, b = 0;
        for( int y = area.y - vr.y; y < ( ( area.y - vr.y ) + area.height ); ++y ) {
            for( int x = area.x - vr.x; x < ( ( area.x - vr.x ) + area.width ); ++x ) {
                a += difference( base.getRGB( x, y ), ref.getRGB( x, y ) );
                b += difference( base.getRGB( x, y ), lod.getRGB( x, y ) );
            }
        }
        final double ratio = ( a == 0 ) ? 0 : ( b / a );
        if ( !( ratio >= DARK_ENOUGH ) ) {
            fail( ok, what + ": the overview is paler than drawn branch by branch (ink " + ratio + " of it)" );
        }
    }

    private static int difference( final int p, final int q ) {
        return Math.abs( ( ( p >> 16 ) & 0xFF ) - ( ( q >> 16 ) & 0xFF ) ) + Math.abs( ( ( p >> 8 ) & 0xFF ) - ( ( q >> 8 ) & 0xFF ) )
                + Math.abs( ( p & 0xFF ) - ( q & 0xFF ) );
    }

    /** Measured 2026-12-15: root left, bars sealed 1.02, bars meeting mid-pixel 0.80, half-pixel lines 0.72; root top,
     *  sealed 1.02, meeting mid-pixel 0.84. */
    private static final double DARK_ENOUGH = 0.9;

    /** A tip inside a subtree drawn as a line, found: its mark is in the miniature where the tip is. */
    private static void foundMarkInsideALine( final boolean[] ok, final String what, final TreePanel tp ) {
        final PhylogenyNode[] pre = tp.nodesInPreorderForTest();
        PhylogenyNode tip = null;
        for( final float[] l : tp.overviewLinesForTest() ) {
            final PhylogenyNode n = pre[ ( int ) l[ 0 ] ];
            if ( ( l[ 4 ] == 1 ) && !n.isExternal() ) {
                tip = n.getChildNode( 0 );
                while ( !tip.isExternal() ) {
                    tip = tip.getChildNode( tip.getNumberOfDescendants() - 1 );
                }
                break;
            }
        }
        if ( tip == null ) {
            fail( ok, what + ": fixture: no line to find a tip in" );
            return;
        }
        final int found = tp.getTreeColorSet().getFoundColor0().getRGB() & 0xFFFFFF;
        final int before = foundPixels( tp, tip, found );
        tp.setFoundNodes0( Collections.singleton( tip.getId() ) );
        paint( tp );
        final int after = foundPixels( tp, tip, found );
        tp.setFoundNodes0( null );
        paint( tp );
        if ( before != 0 ) {
            fail( ok, what + ": fixture: the found colour is in the miniature before anything is found" );
        }
        else if ( after == 0 ) {
            fail( ok, what + ": a found tip inside a subtree drawn as a line lost its mark" );
        }
    }

    /** Pixels of the found colour, mostly opaque, within 3 px of {@code tip} in the miniature's image: a mark on top
     *  covers at least one whole pixel (it is 2 px wide), one under a bar none. */
    private static int foundPixels( final TreePanel tp, final PhylogenyNode tip, final int found ) {
        final BufferedImage img = tp.overviewImageForTest();
        final Point o = tp.overviewImageOriginForTest();
        final int cx = Math.round( tip.getXSecondary() - o.x ), cy = Math.round( tip.getYSecondary() - o.y );
        int n = 0;
        for( int y = cy - 3; y <= ( cy + 3 ); ++y ) {
            for( int x = cx - 3; x <= ( cx + 3 ); ++x ) {
                if ( ( x >= 0 ) && ( y >= 0 ) && ( x < img.getWidth() ) && ( y < img.getHeight() ) ) {
                    final int p = img.getRGB( x, y );
                    if ( ( ( p >>> 24 ) > 128 ) && near( p & 0xFFFFFF, found ) ) {
                        ++n;
                    }
                }
            }
        }
        return n;
    }

    private static boolean near( final int a, final int b ) {
        return ( Math.abs( ( ( a >> 16 ) & 0xFF ) - ( ( b >> 16 ) & 0xFF ) ) < 40 )
                && ( Math.abs( ( ( a >> 8 ) & 0xFF ) - ( ( b >> 8 ) & 0xFF ) ) < 40 )
                && ( Math.abs( ( a & 0xFF ) - ( b & 0xFF ) ) < 40 );
    }

    /** The parent of a line's deepest tip collapsed, as the node menu collapses it: the line ends at what is still laid
     *  out, not at the tip's stale position. */
    private static void collapsedCladeEndsTheLine( final boolean[] ok, final String what, final TreePanel tp,
                                                   final boolean miniature ) {
        final PhylogenyNode[] pre = tp.nodesInPreorderForTest();
        PhylogenyNode clade = null;
        for( final float[] l : tp.overviewLinesForTest() ) {
            final PhylogenyNode n = pre[ ( int ) l[ 0 ] ];
            PhylogenyNode deepest = n;
            for( final PhylogenyNode d : laidOut( n ) ) {
                if ( x( d, miniature ) > x( deepest, miniature ) ) {
                    deepest = d;
                }
            }
            if ( deepest.isExternal() && ( deepest.getParent() != n ) && !deepest.getParent().isCollapse() ) {
                clade = deepest.getParent();
                break;
            }
        }
        if ( clade == null ) {
            fail( ok, what + ": fixture: no line whose deepest tip has a parent inside it" );
            return;
        }
        final float stale = deepestX( clade, miniature );
        tp.collapse( clade );
        paint( tp );
        if ( !clade.isCollapse() ) {
            fail( ok, what + ": the clade did not collapse" );
            return;
        }
        // which line holds the collapsed clade now
        final PhylogenyNode[] now = tp.nodesInPreorderForTest();
        float[] holder = null;
        for( final float[] l : tp.overviewLinesForTest() ) {
            for( PhylogenyNode a = clade; a != null; a = a.getParent() ) {
                if ( a == now[ ( int ) l[ 0 ] ] ) {
                    holder = l;
                }
            }
        }
        if ( holder == null ) {
            fail( ok, what + ": fixture: after the collapse no line holds the clade" );
            return;
        }
        // the stale tip still sits where it was laid out before; the precondition: it would make a difference
        float stale_tip = -Float.MAX_VALUE;
        for( int i = 0; i < clade.getNumberOfDescendants(); ++i ) {
            stale_tip = Math.max( stale_tip, x( clade.getChildNode( i ), miniature ) );
        }
        final PhylogenyNode line_node = now[ ( int ) holder[ 0 ] ];
        if ( !( stale_tip > deepestX( line_node, miniature ) ) ) {
            fail( ok, what + ": fixture: the collapsed clade's stale tips (" + stale_tip + ", before " + stale
                    + ") are not past the line's end (" + deepestX( line_node, miniature ) + ")" );
            return;
        }
        linesAreTheSubtrees( ok, what + ", a clade collapsed", tp, miniature );
    }

    private static BufferedImage copy( final BufferedImage img ) {
        if ( img == null ) {
            return null;
        }
        return new BufferedImage( img.getColorModel(), img.copyData( null ), img.isAlphaPremultiplied(), null );
    }

    private static boolean samePixels( final BufferedImage a, final BufferedImage b ) {
        if ( ( a.getWidth() != b.getWidth() ) || ( a.getHeight() != b.getHeight() ) ) {
            return false;
        }
        for( int y = 0; y < a.getHeight(); ++y ) {
            for( int x = 0; x < a.getWidth(); ++x ) {
                if ( a.getRGB( x, y ) != b.getRGB( x, y ) ) {
                    return false;
                }
            }
        }
        return true;
    }

    private static void fail( final boolean[] ok, final String msg ) {
        System.out.println( "  [OverviewLevelOfDetailTest] " + msg );
        ok[ 0 ] = false;
    }

    private OverviewLevelOfDetailTest() {
    }
}
