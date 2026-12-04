// Tests that a circular tip label cut to fit stays beside its tip on both halves of the circle.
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

import java.awt.FontMetrics;
import java.awt.Graphics2D;
import java.awt.GraphicsEnvironment;
import java.awt.Rectangle;
import java.awt.image.BufferedImage;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.Taxonomy;

/**
 * In the circular layout a tip label wider than its share of the radius is cut with an ellipsis. On the left half of
 * the circle a label is flipped so that it still reads left to right, which anchors it by its END; that end was
 * computed from the taxonomy's UNCUT width, so a cut label stood its missing width away from its tip: under the
 * metadata rings, and past the edge of a small fixed-size export (found on the Filoviridae panel of the paper's
 * figure, 2026-12-04; what had looked like rings clipped by the export).
 * <p>
 * Pinned here, on a 16-tip tree whose tips are named by long scientific names, in a window small enough to cut them:
 * every drawn label -- left half and right -- begins within a few pixels of its tip; the left half is no farther off
 * than the right; and the same holds, as the control, for short names that are drawn whole. Read from the PICTURE
 * -- the letters' ink just outside each tip -- because the box the paint records for a label was wrong in the same
 * way as its place (a first version of this test read the boxes, and passed on the release that had the fault).
 * <p>
 * Headful; a green no-op when headless.
 */
public final class RadialCutLabelAnchorTest {

    /** How far from its tip a label may begin: the node mark's half size, the gap after it, and rounding. */
    private static final double CLEARANCE = 14;

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "RadialCutLabelAnchor: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        boolean ok = true;
        try {
            ok &= run( 520, 560, true );
            ok &= run( 900, 780, false );
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            ok = false;
        }
        return ok;
    }

    /** @param cut long names in a small window, cut (the case under test), or short names drawn whole (the control) */
    private static boolean run( final int width, final int height, final boolean cut ) throws Exception {
        final String what = cut ? "names cut" : "names whole";
        final Phylogeny phy = tree( cut );
        final boolean[] ok = { true };
        final MainFrame[] mf = new MainFrame[ 1 ];
        SwingUtilities.invokeAndWait( () -> {
            mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration(), what );
            mf[ 0 ]._window.setSize( width, height );
            mf[ 0 ]._window.validate();
        } );
        Thread.sleep( 500 ); // the window's own first layout (a clamped resize is reported late without a window manager)
        SwingUtilities.invokeAndWait( () -> {
            try {
                final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                final ControlPanel cp = tp.getControlPanel();
                tp.getOptions().setShowOverview( false );
                tp.setOvOn( false );
                cp.setCheckbox( DisplayOption.SHORTEN_LABELS, false );
                cp.setCheckbox( DisplayOption.SHOW_TAXONOMY_COMMON_NAMES, cut );
                cp.setCheckbox( DisplayOption.SHOW_NODE_NAMES, true );
                cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, false ); // every label drawn, so every tip is asked
                tp.setPhylogenyGraphicsType( Options.PHYLOGENY_GRAPHICS_TYPE.CIRCULAR );
                mf[ 0 ].showWhole();
                mf[ 0 ]._window.validate();
                paint( tp );
                tp.setRecordLabelBoxesForTest( true ); // a fresh list: the next paint's labels and no others
                final BufferedImage picture = paint( tp );
                final Rectangle view = tp.getVisibleRect();
                final java.awt.Point centre = tp.circularCenterForTest();
                if ( !check( centre != null, what + ": NOT CHECKED -- the circular layout gave no centre" ) ) {
                    ok[ 0 ] = false;
                    return;
                }
                final Map<Long, PhylogenyNode> tips = new HashMap<>();
                for( final PhylogenyNode t : phy.getExternalNodes() ) {
                    tips.put( t.getId(), t );
                }
                final FontMetrics fm = tp.getFontMetrics( tp.getMainPanel().getTreeFontSet().getLargeFont() );
                final List<double[]> boxes = tp.labelBoxesForTest();
                int left = 0, right = 0, shortened = 0;
                double widest = 0, narrowest = Double.MAX_VALUE;
                double worst_left = 0, worst_right = 0;
                for( final double[] b : boxes ) {
                    final PhylogenyNode t = tips.get( (long) b[ 5 ] );
                    if ( t == null ) {
                        continue;
                    }
                    // the two ends of the label's box along its own direction; the nearer one is where it begins
                    final double ex = b[ 2 ] * Math.cos( b[ 4 ] ), ey = b[ 2 ] * Math.sin( b[ 4 ] );
                    final double begins = Math.min( Math.hypot( ( b[ 0 ] - ex ) - t.getXcoord(), ( b[ 1 ] - ey ) - t.getYcoord() ),
                                                    Math.hypot( ( b[ 0 ] + ex ) - t.getXcoord(), ( b[ 1 ] + ey ) - t.getYcoord() ) );
                    final boolean on_left = t.getXcoord() < ( centre.x - 20 );
                    final boolean on_right = t.getXcoord() > ( centre.x + 20 );
                    if ( on_left ) {
                        ++left;
                        worst_left = Math.max( worst_left, begins );
                    }
                    else if ( on_right ) {
                        ++right;
                        worst_right = Math.max( worst_right, begins );
                    }
                    final int whole = fm.stringWidth( t.getNodeData().getTaxonomy().getScientificName() );
                    if ( ( 2 * b[ 2 ] ) < ( whole - 12 ) ) {
                        ++shortened;
                    }
                    widest = Math.max( widest, 2 * b[ 2 ] );
                    narrowest = Math.min( narrowest, 2 * b[ 2 ] );
                    ok[ 0 ] &= check( begins <= CLEARANCE, what + ": the box of the label of "
                            + t.getNodeData().getTaxonomy().getScientificName() + " (" + ( on_left ? "left" : on_right ? "right" : "middle" )
                            + ") must begin beside its tip, begins " + Math.round( begins ) + " px away" );
                    // ...and the LETTERS: dark ink in the 30 px just outside the tip, along the line from the centre
                    final int ink = inkBeside( picture, view, centre, t );
                    ok[ 0 ] &= check( ink >= 12, what + ": the letters of " + t.getNodeData().getTaxonomy().getScientificName() + " ("
                            + ( on_left ? "left" : on_right ? "right" : "middle" ) + ") must begin beside its tip: " + ink
                            + " inked px in the 30 px outside it (drawn " + Math.round( 2 * b[ 2 ] ) + " px wide, " + whole
                            + " px whole)" );
                }
                ok[ 0 ] &= check( ( left >= 4 ) && ( right >= 4 ), what + ": precondition: labels drawn on both halves: " + left
                        + " left, " + right + " right, of " + boxes.size() );
                ok[ 0 ] &= check( cut ? ( shortened >= 8 ) : ( shortened == 0 ), what + ": precondition: " + ( cut
                        ? "the long names are cut" : "the short names are drawn whole" ) + " (" + shortened + " of "
                        + boxes.size() + " cut)" );
                if ( cut ) {
                    // every name is cut at the one cap, whatever followed it (a common name, a node name): the labels
                    // are as wide as each other to within the one letter the cut may fall short by
                    ok[ 0 ] &= check( ( widest - narrowest ) <= 14, what + ": cut at one cap, the labels are of one width: "
                            + Math.round( narrowest ) + " to " + Math.round( widest ) + " px" );
                }
                ok[ 0 ] &= check( worst_left <= ( worst_right + 3 ), what + ": the left half is no farther from its tips than the "
                        + "right: " + Math.round( worst_left ) + " against " + Math.round( worst_right ) + " px" );
            }
            finally {
                mf[ 0 ].dispose();
            }
        } );
        return ok[ 0 ];
    }

    /**
     * Dark pixels just outside a tip: from 8 px (past the node mark) to 38 px along the line from the circle's
     * centre through the tip, 3 px either side of it. A label that begins beside its tip puts its first letters
     * there; a dotted leader to a label standing farther out is too faint to count.
     */
    private static int inkBeside( final BufferedImage img, final Rectangle view, final java.awt.Point centre, final PhylogenyNode t ) {
        final double dx = t.getXcoord() - centre.x, dy = t.getYcoord() - centre.y;
        final double r = Math.hypot( dx, dy );
        final double ux = dx / r, uy = dy / r;
        int n = 0;
        for( int along = 8; along <= 38; ++along ) {
            for( int across = -3; across <= 3; ++across ) {
                final int x = (int) Math.round( ( t.getXcoord() + ( ux * along ) ) - ( uy * across ) ) - view.x;
                final int y = (int) Math.round( t.getYcoord() + ( uy * along ) + ( ux * across ) ) - view.y;
                if ( ( x < 0 ) || ( y < 0 ) || ( x >= img.getWidth() ) || ( y >= img.getHeight() ) ) {
                    continue;
                }
                final int p = img.getRGB( x, y );
                if ( ( ( ( p >> 16 ) & 0xFF ) < 140 ) || ( ( ( p >> 8 ) & 0xFF ) < 140 ) || ( ( p & 0xFF ) < 140 ) ) {
                    ++n;
                }
            }
        }
        return n;
    }

    private static BufferedImage paint( final TreePanel tp ) {
        final Rectangle vr = tp.getVisibleRect();
        final BufferedImage img = new BufferedImage( Math.max( 1, vr.width ), Math.max( 1, vr.height ),
                                                     BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = img.createGraphics();
        g.setRenderingHints( tp.screenRenderingHintsForTest() );
        g.translate( -vr.x, -vr.y );
        g.setClip( vr );
        tp.paintPhylogeny( g, false, false, 0, 0, 0, 0 );
        g.dispose();
        return img;
    }

    /** Sixteen tips, a balanced tree without branch lengths (a cladogram: every tip stands on the ring), each tip
     *  named by a scientific name and nothing else: 45 to 60 characters, or (the control) a dozen. */
    private static Phylogeny tree( final boolean long_names ) {
        final String[] genera = { "Orthoebolavirus", "Orthomarburgvirus", "Dianlovirus", "Cuevavirus" };
        final String[] species = { "zairense from the northern river basin", "marburgense of the highland caves",
                "bundibugyoense collected in the dry season", "restonense imported with the macaques" };
        final PhylogenyNode[] level = new PhylogenyNode[ 16 ];
        for( int i = 0; i < 16; ++i ) {
            final PhylogenyNode n = new PhylogenyNode();
            final Taxonomy t = new Taxonomy();
            final String sp = species[ ( i / 4 ) % 4 ];
            t.setScientificName( long_names ? ( genera[ i % 4 ] + " " + sp ) : ( genera[ i % 4 ].substring( 0, 9 ) + " " + ( i + 1 ) ) );
            if ( long_names ) {
                // a second part after the scientific name (dropped where the name is cut), and on every other tip a
                // node name after the taxonomy (dropped too): neither may count towards the label's width
                t.setCommonName( "filovirus of the long name" );
                if ( ( i % 2 ) == 0 ) {
                    n.setName( "isolate_" + i + "_with_a_name" );
                }
            }
            n.getNodeData().addTaxonomy( t );
            level[ i ] = n;
        }
        PhylogenyNode[] nodes = level;
        while ( nodes.length > 1 ) {
            final PhylogenyNode[] up = new PhylogenyNode[ nodes.length / 2 ];
            for( int i = 0; i < up.length; ++i ) {
                up[ i ] = new PhylogenyNode();
                up[ i ].addAsChild( nodes[ 2 * i ] );
                up[ i ].addAsChild( nodes[ ( 2 * i ) + 1 ] );
            }
            nodes = up;
        }
        final Phylogeny phy = new Phylogeny();
        phy.setRoot( nodes[ 0 ] );
        phy.setRooted( true );
        phy.externalNodesHaveChanged();
        return phy;
    }

    private static boolean check( final boolean condition, final String message ) {
        if ( !condition ) {
            System.out.println( "  [RadialCutLabelAnchorTest] " + message );
        }
        return condition;
    }
}
