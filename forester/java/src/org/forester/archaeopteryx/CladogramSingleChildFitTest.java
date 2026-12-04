// Tests that a lined-up cladogram with single-child nodes is fitted into its panel.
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

import java.awt.Graphics2D;
import java.awt.GraphicsEnvironment;
import java.awt.Rectangle;
import java.awt.image.BufferedImage;

import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;

/**
 * A lined-up cladogram steps a node with ONE child's child one x distance right, past the column every other tip
 * lines up in. The fit used to divide the width for that column alone, so a tip under such nodes ran off the panel:
 * its label was cut (4 px on a 4-tip tree of nested taxa) or the tip itself stood hundreds of pixels past the right
 * edge, with nothing to scroll to (a chain of seven). Pinned here:
 * <ul>
 * <li>with a chain of single-child nodes, and with the nested-taxa shape, every tip's label ends inside the panel;</li>
 * <li>the count the fit adds ({@code cladogramExtraStepsForTest}): the longest run on any path, 0 without such
 * nodes, 0 in a phylogram, 0 in the cladogram that is not lined up, and nothing below a collapsed clade;</li>
 * <li>a tree without single-child nodes still lines its tips up in one column.</li>
 * </ul>
 * Headful; a green no-op when headless.
 */
public final class CladogramSingleChildFitTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "CladogramSingleChildFit: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        boolean ok = true;
        try {
            // a chain of seven single-child nodes above one tip, beside a plain tip
            ok &= fits( "a chain of seven", tree( chain( 7, tip( "Alpha_long_tip_name" ) ), tip( "Beta_tip_name" ) ), 7, false,
                        null );
            // nested taxa: a single-child root, one family holding one genus holding one species, another holding
            // one genus of one species and two more species
            final PhylogenyNode order = node( chain( 2, tip( "Methanoliparum_thermophilum" ) ),
                                              node( chain( 1, tip( "Methanolliviera_hydrocarbonicum" ) ),
                                                    tip( "Methanolliviera_sp_GoM_asphalt" ),
                                                    tip( "Methanolliviera_sp_GoM_oil" ) ) );
            ok &= fits( "nested taxa", tree( order ), 3, false, null );
            // no single-child node: nothing is added, and the tips stand in one column
            ok &= fits( "a plain tree", tree( node( node( tip( "a1" ), tip( "a2" ) ), node( tip( "b1" ), tip( "b2" ) ) ),
                                              node( tip( "c1" ), node( tip( "d1" ), tip( "d2" ) ) ) ), 0, false, null );
            // the same chain with branch lengths is drawn as a phylogram: x comes from the lengths, nothing is added
            ok &= fits( "a chain of seven, with branch lengths", tree( chain( 7, tip( "Alpha_long_tip_name" ) ),
                                                                       tip( "Beta_tip_name" ) ), 0, true, null );
            // a chain below a clade that is collapsed is not laid out, so it does not count
            final PhylogenyNode clade = node( chain( 4, tip( "inside_1" ) ), tip( "inside_2" ) );
            ok &= fits( "a chain inside a collapsed clade", tree( clade, chain( 1, tip( "outside_1" ) ), tip( "outside_2" ) ),
                        4, false, clade );
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            ok = false;
        }
        return ok;
    }

    /**
     * Opens the tree as the application does and checks the fit.
     *
     * @param expected_steps what the fit must add for this tree as opened
     * @param with_lengths   give every branch a length, so that the tree opens as a phylogram
     * @param collapse       a clade to collapse afterwards (the count must then be 1: the chain of one outside it), or null
     */
    private static boolean fits( final String what, final Phylogeny phy, final int expected_steps, final boolean with_lengths,
                                 final PhylogenyNode collapse ) throws Exception {
        if ( with_lengths ) {
            int k = 0;
            for( final org.forester.phylogeny.iterators.PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext(); ) {
                it.next().setDistanceToParent( 0.05 + ( ( k++ % 5 ) * 0.02 ) );
            }
        }
        final boolean[] ok = { true };
        final MainFrame[] mf = new MainFrame[ 1 ];
        SwingUtilities.invokeAndWait( () -> {
            mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration(), what );
            mf[ 0 ]._window.setSize( 900, 700 );
            mf[ 0 ]._window.validate();
        } );
        Thread.sleep( 400 ); // the window's own first layout
        SwingUtilities.invokeAndWait( () -> {
            try {
                final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                final ControlPanel cp = tp.getControlPanel();
                tp.setPhylogenyGraphicsType( Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
                mf[ 0 ].showWhole();
                mf[ 0 ]._window.validate();
                paint( tp );
                ok[ 0 ] &= check( cp.isDrawPhylogram() == with_lengths, what + ": precondition: opened as a "
                        + ( with_lengths ? "phylogram" : "cladogram" ) );
                ok[ 0 ] &= check( tp.cladogramExtraStepsForTest() == expected_steps, what + ": the fit must add "
                        + expected_steps + " step(s) for single-child nodes, adds " + tp.cladogramExtraStepsForTest() );
                ok[ 0 ] &= inside( what, phy, tp );
                if ( expected_steps == 0 ) {
                    // no single-child node (or a phylogram): the plain tree's tips stand in ONE column
                    if ( !with_lengths ) {
                        float min = Float.MAX_VALUE, max = -Float.MAX_VALUE;
                        for( final PhylogenyNode t : phy.getExternalNodes() ) {
                            min = Math.min( min, t.getXcoord() );
                            max = Math.max( max, t.getXcoord() );
                        }
                        ok[ 0 ] &= check( ( max - min ) < 0.01, what + ": without single-child nodes the tips line up in one "
                                + "column, they span " + min + " to " + max );
                    }
                }
                else {
                    // the precondition of "inside": the deepest tip does stand past the others' column
                    float min = Float.MAX_VALUE, max = -Float.MAX_VALUE;
                    for( final PhylogenyNode t : phy.getExternalNodes() ) {
                        min = Math.min( min, t.getXcoord() );
                        max = Math.max( max, t.getXcoord() );
                    }
                    ok[ 0 ] &= check( ( max - min ) > ( 0.9 * tp.getXdistance() ), what + ": precondition: a tip under "
                            + "single-child nodes stands at least a step past the others (" + min + " to " + max + ", step "
                            + tp.getXdistance() + ")" );
                    // the cladogram that is not lined up steps every node by one distance: its own divisor, nothing added
                    tp.getOptions().setCladogramType( Options.CLADOGRAM_TYPE.NON_LINED_UP );
                    ok[ 0 ] &= check( tp.cladogramExtraStepsForTest() == 0, what + ": the cladogram that is not lined up "
                            + "adds nothing, adds " + tp.cladogramExtraStepsForTest() );
                    tp.getOptions().setCladogramType( AptxConstants.CLADOGRAM_TYPE_DEFAULT );
                }
                if ( expected_steps == 7 ) {
                    // the overview's miniature is stepped the same way and must stay inside its box: zoomed in (the
                    // overview's sizes come from updateOvSizes), then after a layout pass at this size (they come from
                    // the fit itself, as on a window resize)
                    tp.getOptions().setShowOverview( true );
                    for( int i = 0; ( i < 12 ) && ( tp.getHeight() < ( 2 * tp.getVisibleRect().height ) ); ++i ) {
                        cp.zoomInY( 1.5f );
                    }
                    mf[ 0 ]._window.validate();
                    ok[ 0 ] &= overviewInside( what + ", zoomed in", tp );
                    tp.calcParametersForPainting( tp.getWidth(), tp.getHeight() );
                    ok[ 0 ] &= overviewInside( what + ", zoomed in, after a layout pass", tp );
                    tp.getOptions().setShowOverview( false );
                    tp.setOvOn( false );
                }
                if ( collapse != null ) {
                    tp.collapse( collapse );
                    mf[ 0 ].showWhole();
                    mf[ 0 ]._window.validate();
                    paint( tp );
                    ok[ 0 ] &= check( tp.cladogramExtraStepsForTest() == 1, what + ": collapsed, only the chain of one "
                            + "outside the clade counts, the fit adds " + tp.cladogramExtraStepsForTest() );
                    ok[ 0 ] &= inside( what + ", collapsed", phy, tp );
                }
            }
            finally {
                mf[ 0 ].dispose();
            }
        } );
        return ok[ 0 ];
    }

    /** Every displayed tip's label ends inside the panel, and the panel is not wider than what is seen of it. */
    private static boolean inside( final String what, final Phylogeny phy, final TreePanel tp ) {
        boolean ok = check( tp.getWidth() <= ( tp.getVisibleRect().width + 1 ), what + ": precondition: fitted, the panel ("
                + tp.getWidth() + " px) is no wider than its viewport (" + tp.getVisibleRect().width + ")" );
        int checked = 0;
        for( final PhylogenyNode t : phy.getExternalNodes() ) {
            boolean hidden = false;
            for( PhylogenyNode p = t.getParent(); p != null; p = p.getParent() ) {
                hidden |= p.isCollapse();
            }
            if ( hidden ) {
                continue;
            }
            ++checked;
            // the label starts past the node mark (labelSegmentStartX) and is as wide as labelTextWidth measures it
            final float right = TreePanel.labelSegmentStartX( t.getXcoord(), tp.effectiveNodeHalfBoxSize( t ), 0 )
                    + tp.labelTextWidthForTest( t );
            ok &= check( t.getXcoord() > 0, what + ": precondition: tip " + t.getName() + " was laid out" );
            ok &= check( right <= tp.getWidth(), what + ": the label of tip " + t.getName() + " must end inside the panel: it "
                    + "ends at " + right + " of " + tp.getWidth() + " px" );
        }
        return ok & check( checked >= 2, what + ": precondition: at least two tips are displayed" );
    }

    /** What the overview adds to the picture (its miniature and its viewport box) ends inside the overview's box. */
    private static boolean overviewInside( final String what, final TreePanel tp ) {
        paint( tp );
        final BufferedImage with = paint( tp );
        final boolean shown = tp.getOptions().isShowOverview() && tp.isOvOn();
        tp.getOptions().setShowOverview( false );
        final BufferedImage without = paint( tp );
        tp.getOptions().setShowOverview( true );
        int right = -1, count = 0;
        for( int x = 0; x < with.getWidth(); ++x ) {
            for( int y = 0; y < with.getHeight(); ++y ) {
                if ( with.getRGB( x, y ) != without.getRGB( x, y ) ) {
                    right = Math.max( right, x );
                    ++count;
                }
            }
        }
        final float box_right = tp.overviewBoxRightForTest();
        return check( shown && ( count > 50 ), what + ": precondition: the overview is shown and drawn (" + count + " px)" )
                & check( right <= ( box_right + 3 ), what + ": the overview's miniature must end inside its box: it reaches x "
                        + right + ", the box ends at " + box_right );
    }

    private static BufferedImage paint( final TreePanel tp ) {
        final Rectangle vr = tp.getVisibleRect();
        final BufferedImage img = new BufferedImage( Math.max( 1, vr.width ), Math.max( 1, vr.height ),
                                                     BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = img.createGraphics();
        g.translate( -vr.x, -vr.y );
        g.setClip( vr );
        tp.paintPhylogeny( g, false, false, 0, 0, 0, 0 );
        g.dispose();
        return img;
    }

    private static Phylogeny tree( final PhylogenyNode... children ) {
        final Phylogeny phy = new Phylogeny();
        phy.setRoot( node( children ) );
        phy.setRooted( true );
        phy.externalNodesHaveChanged();
        return phy;
    }

    private static PhylogenyNode node( final PhylogenyNode... children ) {
        final PhylogenyNode n = new PhylogenyNode();
        for( final PhylogenyNode c : children ) {
            n.addAsChild( c );
        }
        return n;
    }

    private static PhylogenyNode tip( final String name ) {
        final PhylogenyNode n = new PhylogenyNode();
        n.setName( name );
        return n;
    }

    /** {@code length} single-child nodes, one above the other, above {@code bottom}. */
    private static PhylogenyNode chain( final int length, final PhylogenyNode bottom ) {
        PhylogenyNode n = bottom;
        for( int i = 0; i < length; ++i ) {
            n = node( n );
        }
        return n;
    }

    private static boolean check( final boolean condition, final String message ) {
        if ( !condition ) {
            System.out.println( "  [CladogramSingleChildFitTest] " + message );
        }
        return condition;
    }
}
