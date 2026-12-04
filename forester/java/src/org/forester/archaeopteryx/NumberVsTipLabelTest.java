// Tests that a rectangular branch number gives way to a tip label.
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
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import javax.swing.SwingUtilities;

import org.forester.archaeopteryx.Options.TREE_ORIENTATION;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.Confidence;

/**
 * In the rectangular layout with the root at the left, with auto-hide on, a support value or a branch-length value
 * whose ink would run into the ink of a shown tip label is not drawn (Christian, 2026-12-04; the radial layouts
 * have had the rule since 2026-09).
 * <p>
 * The fixture is sixteen pairs of tips, each pair on a parent whose branch is far shorter than the number written on
 * it, the tips right behind: the parent's support value (written under its branch) runs into the lower tip's name,
 * its branch length (written above) into the upper tip's. The TWIN differs in nothing but the length of those sixteen
 * branches: long enough to hold their numbers, which are then drawn.
 * <p>
 * Checked by counters (which nodes' numbers were refused for a label) and, independently of the rule's own
 * arithmetic, by pixels: what the numbers add to the picture never falls inside the middle band of a tip's name with
 * the rule on, and does with it off.
 * <p>
 * Deliberate non-behaviour, pinned too: with auto-hide off every number is drawn; nothing is refused while the tips'
 * data are hidden, or in a vertical orientation (whose numbers stand beside their branch).
 * <p>
 * Headful; a green no-op when headless.
 */
public final class NumberVsTipLabelTest {

    private static final int PAIRS = 16;

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "NumberVsTipLabel: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        boolean ok = true;
        try {
            ok &= run( true );
            ok &= run( false );
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            ok = false;
        }
        return ok;
    }

    /** @param crowded the fixture whose numbers do not fit their branches, or its twin whose numbers do */
    private static boolean run( final boolean crowded ) throws Exception {
        final String what = crowded ? "short branches" : "the twin with long branches";
        final List<PhylogenyNode> parents = new ArrayList<>();
        final Phylogeny phy = pairs( crowded, parents );
        final boolean[] ok = { true };
        final MainFrame[] mf = new MainFrame[ 1 ];
        SwingUtilities.invokeAndWait( () -> {
            mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration(), what );
            mf[ 0 ]._window.setSize( 900, 760 );
            mf[ 0 ]._window.validate();
        } );
        Thread.sleep( 400 ); // the window's own first layout
        SwingUtilities.invokeAndWait( () -> {
            try {
                final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                final ControlPanel cp = tp.getControlPanel();
                tp.setPhylogenyGraphicsType( Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
                tp.getOptions().setShowOverview( false );
                tp.setOvOn( false );
                cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, true );
                cp.setCheckbox( DisplayOption.WRITE_CONFIDENCE_VALUES, false );
                cp.setCheckbox( DisplayOption.WRITE_BRANCH_LENGTH_VALUES, false );
                tp.setRecordNumbersRefusedForTipLabelsForTest( true );
                mf[ 0 ].showWhole();
                // rows 17 to 20 px apart: every name is shown, and a number beside a pair's parent is half a row
                // from each of the pair's names
                for( int i = 0; ( i < 200 ) && ( ( 2 * tp.getYdistance() ) > 20 ); ++i ) {
                    cp.zoomOutY( 0.98f );
                }
                for( int i = 0; ( i < 200 ) && ( ( 2 * tp.getYdistance() ) < 17 ); ++i ) {
                    cp.zoomInY( 1.02f );
                }
                mf[ 0 ]._window.validate();
                final BufferedImage bare = paint( tp );
                final float rows = 2 * tp.getYdistance();
                if ( !check( ( rows >= 17 ) && ( rows <= 20 ) && ( tp.dynamicHidingFactorForTest() <= 1 )
                        && cp.isDrawPhylogram() && ( tp.getHeight() <= ( tp.getVisibleRect().height + 1 ) ), what
                                + ": NOT CHECKED -- the fixture needs a phylogram wholly in view with every name shown, rows 17-20 px"
                                + " apart: rows " + rows + ", hiding factor " + tp.dynamicHidingFactorForTest() + ", panel "
                                + tp.getHeight() + " in " + tp.getVisibleRect().height ) ) {
                    ok[ 0 ] = false;
                    return;
                }
                final float[] placed = positions( phy );
                // ---- support values ----
                cp.setCheckbox( DisplayOption.WRITE_CONFIDENCE_VALUES, true );
                ok[ 0 ] &= numbers( what + ", support values", crowded, phy, parents, tp, bare, placed );
                final int drawn = tp.numbersDrawnForTest(), refused = tp.numbersRefusedForLabelsForTest();
                // a repaint decides alike, and the remembered claims hold only numbers no label refused
                paint( tp );
                final int[] work = tp.claimWorkForTest();
                ok[ 0 ] &= check( ( tp.numbersDrawnForTest() == drawn ) && ( tp.numbersRefusedForLabelsForTest() == refused ),
                                  what + ": a repaint must decide alike: drawn " + drawn + " then " + tp.numbersDrawnForTest()
                                          + ", refused for a label " + refused + " then " + tp.numbersRefusedForLabelsForTest() );
                ok[ 0 ] &= check( ( work[ 0 ] + work[ 1 ] ) == ( ( tp.numbersDrawnForTest() + tp.numbersSuppressedForTest() )
                        - tp.numbersRefusedForLabelsForTest() ), what + ": a number refused for a label claims nothing and is "
                                + "not remembered: " + Arrays.toString( work ) + " for " + tp.numbersDrawnForTest() + " drawn, "
                                + tp.numbersSuppressedForTest() + " not drawn, " + tp.numbersRefusedForLabelsForTest()
                                + " of them for a label" );
                if ( crowded ) {
                    // an export follows the same rule as the screen
                    final Rectangle vr = tp.getVisibleRect();
                    final BufferedImage export = new BufferedImage( vr.width, vr.height, BufferedImage.TYPE_INT_RGB );
                    final Graphics2D ge = export.createGraphics();
                    tp.paintPhylogeny( ge, false, true, vr.width, vr.height, 0, 0 );
                    ge.dispose();
                    ok[ 0 ] &= check( refusedParents( parents, tp ) == PAIRS, what + ": in an export too every pair's support "
                            + "value gives way: " + refusedParents( parents, tp ) + " of " + PAIRS );
                    mf[ 0 ].showWhole(); // the export laid the tree out its own way
                    for( int i = 0; ( i < 200 ) && ( ( 2 * tp.getYdistance() ) > 20 ); ++i ) {
                        cp.zoomOutY( 0.98f );
                    }
                    mf[ 0 ]._window.validate();
                    // the tips listed bottom-up: the names are found all the same
                    tp.getOptions().setReverseTipOrder( true );
                    paint( tp );
                    ok[ 0 ] &= check( refusedParents( parents, tp ) == PAIRS, what + ": with the tip order reversed every "
                            + "pair's support value gives way: " + refusedParents( parents, tp ) + " of " + PAIRS );
                    tp.getOptions().setReverseTipOrder( false );
                    paint( tp );
                    // the FIRST paint after a zoom step meets the names where they now are, not where they were
                    final float last_y = parents.get( PAIRS - 1 ).getYcoord();
                    cp.zoomOutY( 0.9f );
                    mf[ 0 ]._window.validate();
                    paint( tp );
                    ok[ 0 ] &= check( ( refusedParents( parents, tp ) == PAIRS )
                            && ( ( last_y - parents.get( PAIRS - 1 ).getYcoord() ) > 20 ), what + ": the first paint after a "
                                    + "zoom step (the last pair moved from " + last_y + " to "
                                    + parents.get( PAIRS - 1 ).getYcoord() + "): every pair's support value gives way: "
                                    + refusedParents( parents, tp ) + " of " + PAIRS );
                    cp.zoomInY( 1 / 0.9f );
                    mf[ 0 ]._window.validate();
                    paint( tp );
                    // NOT with auto-hide off: everything is drawn
                    cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, false );
                    paint( tp );
                    ok[ 0 ] &= check( ( tp.numbersRefusedForLabelsForTest() == 0 ) && ( tp.numbersDrawnForTest() == PAIRS ),
                                      what + ": with auto-hide off every support value is drawn: " + tp.numbersDrawnForTest()
                                              + " of " + PAIRS + ", refused for a label " + tp.numbersRefusedForLabelsForTest() );
                    cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, true );
                    // NOT while the tips' data are hidden: there is no name to give way to
                    tp.setShowExternalDataForThisTab( false );
                    paint( tp );
                    ok[ 0 ] &= check( tp.numbersRefusedForLabelsForTest() == 0, what + ": with the tips' data hidden nothing is "
                            + "refused for a label: " + tp.numbersRefusedForLabelsForTest() );
                    tp.setShowExternalDataForThisTab( true );
                    paint( tp );
                    ok[ 0 ] &= check( refusedParents( parents, tp ) == PAIRS, what + ": ...and with them shown again all "
                            + PAIRS + " give way: " + refusedParents( parents, tp ) );
                }
                if ( crowded ) {
                    // ---- the question itself, asked of one name: sideways, a number meets it from a pixel inside its
                    // start to a pixel inside its end; up and down, only on the name's own rows ----
                    paint( tp );
                    final PhylogenyNode t = phy.getExternalNodes().get( 9 );
                    final float start = TreePanel.labelSegmentStartX( t.getXcoord(), tp.effectiveNodeHalfBoxSize( t ), 0 );
                    final float end = start + tp.labelTextWidthForTest( t );
                    final float y = t.getYcoord() + 3; // a baseline inside the name's letters
                    ok[ 0 ] &= check( tp.tipLabelInWayOfNumberForTest( "88", start + 20, y, 12 ), what + ": a number written "
                            + "inside a name meets it" );
                    ok[ 0 ] &= check( tp.tipLabelInWayOfNumberForTest( "88", start - 10, y, 14 )
                            && !tp.tipLabelInWayOfNumberForTest( "88", start - 20, y, 14 ), what + ": a number meets a name when "
                                    + "it ends 4 px inside the name's start, not when it ends 6 px before it" );
                    ok[ 0 ] &= check( tp.tipLabelInWayOfNumberForTest( "88", end - 4, y, 14 )
                            && !tp.tipLabelInWayOfNumberForTest( "88", end + 6, y, 14 ), what + ": a number meets a name when "
                                    + "it starts 4 px inside the name's end, not when it starts 6 px past it" );
                    ok[ 0 ] &= check( !tp.tipLabelInWayOfNumberForTest( "88", start + 20, y - ( rows / 2 ), 12 ), what
                            + ": a number half a row above a name's letters (in the gap between two rows) meets neither" );
                    // ---- both kinds shown: a number refused for a name claims nothing, so the lower tip's own branch
                    // length, which the parent's support values would otherwise crowd out, is drawn ----
                    cp.setCheckbox( DisplayOption.WRITE_BRANCH_LENGTH_VALUES, true );
                    paint( tp );
                    ok[ 0 ] &= check( ( tp.numbersRefusedForLabelsForTest() == ( 2 * PAIRS ) )
                            && ( tp.numbersSuppressedForTest() == tp.numbersRefusedForLabelsForTest() ), what + ": with both kinds "
                                    + "shown the parents' " + ( 2 * PAIRS ) + " numbers give way to names and no number to "
                                    + "another number: " + tp.numbersRefusedForLabelsForTest() + " refused for a name, "
                                    + tp.numbersSuppressedForTest() + " not drawn in all" );
                    cp.setCheckbox( DisplayOption.WRITE_BRANCH_LENGTH_VALUES, false );
                }
                // ---- branch-length values ----
                // The view WITHOUT numbers is taken anew: the steps above (an export and a fit, a zoom step out and
                // back) leave the rows where they were to a fraction of a pixel only, and on an X server without a
                // window manager not to the last bit (CI run 47417224527).
                cp.setCheckbox( DisplayOption.WRITE_CONFIDENCE_VALUES, false );
                final BufferedImage bare_again = paint( tp );
                final float rows_again = 2 * tp.getYdistance();
                ok[ 0 ] &= check( ( rows_again >= 16.5 ) && ( rows_again <= 20.5 ) && ( tp.dynamicHidingFactorForTest() <= 1 ),
                                  what + ": precondition: the rows are still 17-20 px apart with every name shown: "
                                          + rows_again + ", hiding factor " + tp.dynamicHidingFactorForTest() );
                final float[] placed_again = positions( phy );
                cp.setCheckbox( DisplayOption.WRITE_BRANCH_LENGTH_VALUES, true );
                ok[ 0 ] &= numbers( what + ", branch lengths", crowded, phy, parents, tp, bare_again, placed_again );
                if ( crowded ) {
                    // NOT in a vertical orientation: its numbers stand beside their branch, its names are tilted
                    cp.setCheckbox( DisplayOption.WRITE_CONFIDENCE_VALUES, true );
                    tp.setTreeOrientation( TREE_ORIENTATION.ROOT_TOP );
                    mf[ 0 ].showWhole();
                    mf[ 0 ]._window.validate();
                    paint( tp );
                    ok[ 0 ] &= check( ( tp.numbersDrawnForTest() > 0 ) && ( tp.numbersRefusedForLabelsForTest() == 0 )
                            && ( tp.numberLabelWorkForTest()[ 0 ] == 0 ), what + ": root at the top, numbers are drawn ("
                                    + tp.numbersDrawnForTest() + "), none is refused for a label ("
                                    + tp.numbersRefusedForLabelsForTest() + ") and no name is gathered ("
                                    + tp.numberLabelWorkForTest()[ 0 ] + ")" );
                    tp.setTreeOrientation( TREE_ORIENTATION.ROOT_LEFT );
                    // names lined up in a column at the right are met THERE, not at their tips
                    cp.setTreeDisplayType( Options.PHYLOGENY_DISPLAY_TYPE.ALIGNED_PHYLOGRAM );
                    tp.getOptions().setPhylogenyDisplayType( Options.PHYLOGENY_DISPLAY_TYPE.ALIGNED_PHYLOGRAM );
                    mf[ 0 ].showWhole();
                    mf[ 0 ]._window.validate();
                    paint( tp );
                    final PhylogenyNode shallow = phy.getExternalNodes().get( 0 ); // its stem is the shortest
                    float deepest = 0;
                    for( final PhylogenyNode t : phy.getExternalNodes() ) {
                        deepest = Math.max( deepest, t.getXcoord() );
                    }
                    ok[ 0 ] &= check( ( cp.getTreeDisplayType() == Options.PHYLOGENY_DISPLAY_TYPE.ALIGNED_PHYLOGRAM )
                            && ( ( deepest - shallow.getXcoord() ) > 60 ), what + ": precondition: names lined up, and the first "
                                    + "tip stands well short of the deepest (" + shallow.getXcoord() + " against " + deepest + ")" );
                    ok[ 0 ] &= check( !tp.tipLabelInWayOfNumberForTest( "88", shallow.getXcoord() + 6, shallow.getYcoord() + 3, 30 )
                            && tp.tipLabelInWayOfNumberForTest( "88", shallow.getXcoord() + 6, shallow.getYcoord() + 3,
                                                               tp.getWidth() ), what + ": a lined-up name is met in its column, not "
                                                                       + "beside its tip" );
                    cp.setTreeDisplayType( Options.PHYLOGENY_DISPLAY_TYPE.UNALIGNED_PHYLOGRAM );
                    tp.getOptions().setPhylogenyDisplayType( Options.PHYLOGENY_DISPLAY_TYPE.UNALIGNED_PHYLOGRAM );
                    // names thinned by auto-hide (every second one shown): a hidden name is in no number's way
                    mf[ 0 ].showWhole();
                    for( int i = 0; ( i < 300 ) && ( tp.dynamicHidingFactorForTest() < 2 ); ++i ) {
                        cp.zoomOutY( 0.97f );
                    }
                    mf[ 0 ]._window.validate();
                    paint( tp );
                    final PhylogenyNode upper = parents.get( 5 ).getChildNode( 0 ), lower = parents.get( 5 ).getChildNode( 1 );
                    ok[ 0 ] &= check( ( tp.dynamicHidingFactorForTest() == 2 ) && ( tp.numberLabelWorkForTest()[ 0 ] == PAIRS ), what
                            + ": with every second name hidden (factor " + tp.dynamicHidingFactorForTest() + ") " + PAIRS
                            + " names are left to meet: " + tp.numberLabelWorkForTest()[ 0 ] );
                    ok[ 0 ] &= check( tp.tipLabelInWayOfNumberForTest( "88", upper.getXcoord() + 20, upper.getYcoord() + 3, 12 )
                            && !tp.tipLabelInWayOfNumberForTest( "88", lower.getXcoord() + 20, lower.getYcoord() + 3, 12 )
                            && ( ( lower.getYcoord() - upper.getYcoord() ) > 6 ), what + ": a shown name is in a number's way, the "
                                    + "hidden one a row below it is not (rows " + ( lower.getYcoord() - upper.getYcoord() )
                                    + " px apart)" );
                    // a collapsed pair shows no tip names: two fewer for a number to meet
                    tp.collapse( parents.get( 3 ) );
                    mf[ 0 ].showWhole();
                    mf[ 0 ]._window.validate();
                    paint( tp );
                    ok[ 0 ] &= check( tp.numberLabelWorkForTest()[ 0 ] == ( ( 2 * PAIRS ) - 2 ), what + ": with one pair collapsed "
                            + ( ( 2 * PAIRS ) - 2 ) + " names are left to meet: " + tp.numberLabelWorkForTest()[ 0 ] );
                }
            }
            finally {
                mf[ 0 ].dispose();
            }
        } );
        return ok[ 0 ];
    }

    /**
     * With one kind of number shown: without the rule, number ink lies on names (crowded) or not (twin); with it,
     * none does, and of the pairs' parents all (crowded) or none (twin) had their number refused for a label.
     */
    private static boolean numbers( final String what, final boolean crowded, final Phylogeny phy,
                                    final List<PhylogenyNode> parents, final TreePanel tp, final BufferedImage bare,
                                    final float[] placed ) {
        tp.setNoNumberLabelRuleForTest( true );
        final BufferedImage through = paint( tp );
        final int through_px = numberInkOnNames( phy, tp, bare, through );
        final int through_refused = tp.numbersRefusedForLabelsForTest();
        tp.setNoNumberLabelRuleForTest( false );
        final BufferedImage ruled = paint( tp );
        final int ruled_px = numberInkOnNames( phy, tp, bare, ruled );
        boolean ok = check( Arrays.equals( placed, positions( phy ) ), what + ": precondition: showing numbers moves no node" );
        ok &= check( through_refused == 0, what + ": precondition: with the rule off nothing is refused for a label: "
                + through_refused );
        final int of_parents = refusedParents( parents, tp );
        if ( crowded ) {
            ok &= check( through_px > ( 4 * PAIRS ), what + ": precondition: without the rule the numbers run into the names ("
                    + through_px + " px of number ink in the names' middle band)" );
            ok &= check( ruled_px == 0, what + ": no number ink may lie in a name's middle band: " + ruled_px + " px" );
            ok &= check( of_parents == PAIRS, what + ": the number of every pair's parent must give way to a name: "
                    + of_parents + " of " + PAIRS );
            // ...and no other: a tip's own branch length, written above its branch, only grazes the name on its row
            ok &= check( tp.numbersRefusedForLabelsForTest() == PAIRS, what + ": only the parents' numbers give way, "
                    + tp.numbersRefusedForLabelsForTest() + " numbers were refused for a label" );
            ok &= check( tp.numberLabelWorkForTest()[ 0 ] == ( 2 * PAIRS ), what + ": every tip's name is one a number may "
                    + "meet: " + tp.numberLabelWorkForTest()[ 0 ] + " of " + ( 2 * PAIRS ) );
        }
        else {
            ok &= check( through_px == 0, what + ": precondition: the long branches hold their numbers clear of the names ("
                    + through_px + " px)" );
            ok &= check( ( of_parents == 0 ) && ( ruled_px == 0 ), what + ": no pair's parent may lose its number: " + of_parents
                    + " refused for a label, " + ruled_px + " px on names" );
            ok &= check( tp.numbersDrawnForTest() >= PAIRS, what + ": the " + PAIRS + " parents' numbers are drawn: "
                    + tp.numbersDrawnForTest() );
        }
        return ok;
    }

    private static int refusedParents( final List<PhylogenyNode> parents, final TreePanel tp ) {
        int n = 0;
        for( final PhylogenyNode p : parents ) {
            if ( tp.numberRefusedForTipLabelForTest( p ) ) {
                ++n;
            }
        }
        return n;
    }

    /**
     * Pixels the numbers added to the picture ({@code with} against {@code bare}, the same view without numbers) that
     * lie in the middle band of a tip's name: its width less 2 px either end, 2 px above its node's row to 3 below
     * -- inside the letters' x-height whatever the name. Geometry of the NAMES only, from the layout's own measure.
     */
    private static int numberInkOnNames( final Phylogeny phy, final TreePanel tp, final BufferedImage bare,
                                         final BufferedImage with ) {
        final Rectangle vr = tp.getVisibleRect();
        int n = 0;
        for( final PhylogenyNode t : phy.getExternalNodes() ) {
            final int x0 = Math.round( TreePanel.labelSegmentStartX( t.getXcoord(), tp.effectiveNodeHalfBoxSize( t ), 0 ) ) + 2
                    - vr.x;
            final int x1 = ( x0 + tp.labelTextWidthForTest( t ) ) - 4;
            final int y0 = Math.round( t.getYcoord() ) - 2 - vr.y;
            for( int x = Math.max( 0, x0 ); ( x < x1 ) && ( x < with.getWidth() ); ++x ) {
                for( int y = Math.max( 0, y0 ); ( y <= ( y0 + 5 ) ) && ( y < with.getHeight() ); ++y ) {
                    if ( with.getRGB( x, y ) != bare.getRGB( x, y ) ) {
                        ++n;
                    }
                }
            }
        }
        return n;
    }

    private static float[] positions( final Phylogeny phy ) {
        final List<PhylogenyNode> tips = phy.getExternalNodes();
        final float[] p = new float[ 2 * tips.size() ];
        for( int i = 0; i < tips.size(); ++i ) {
            p[ 2 * i ] = tips.get( i ).getXcoord();
            p[ ( 2 * i ) + 1 ] = tips.get( i ).getYcoord();
        }
        return p;
    }

    /** What the screen paints: the viewport, clipped to it, with the screen's rendering hints. */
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

    /**
     * Sixteen pairs of tips. Each pair's parent has two support values and hangs on a stem of its own; its branch is
     * 0.004 long (2 to 3 px: the number written on it is ten times as wide) or, in the twin, 0.4 (a quarter of the
     * tree's depth). The tips' own branches are 0.002 and 0.003 long.
     */
    private static Phylogeny pairs( final boolean crowded, final List<PhylogenyNode> parents ) {
        final PhylogenyNode root = new PhylogenyNode();
        for( int i = 0; i < PAIRS; ++i ) {
            final PhylogenyNode stem = new PhylogenyNode();
            stem.setDistanceToParent( 0.6 + ( ( i % 5 ) * 0.07 ) );
            final PhylogenyNode parent = new PhylogenyNode();
            parent.setDistanceToParent( crowded ? 0.004 : 0.4 );
            // two values, as trees from more than one method carry them: written "71.5/60.5", about 50 px wide
            // (one alone, centred on its branch, ends where the name begins)
            parent.getBranchData().addConfidence( new Confidence( 71.5 + i, "bootstrap" ) );
            parent.getBranchData().addConfidence( new Confidence( 60.5 + i, "jackknife" ) );
            final PhylogenyNode upper = new PhylogenyNode();
            upper.setName( "Upper_tip_" + i + "_gypsy" );
            upper.setDistanceToParent( 0.002 );
            final PhylogenyNode lower = new PhylogenyNode();
            lower.setName( "Lower_tip_" + i + "_Quay" );
            lower.setDistanceToParent( 0.003 );
            parent.addAsChild( upper );
            parent.addAsChild( lower );
            stem.addAsChild( parent );
            root.addAsChild( stem );
            parents.add( parent );
        }
        final Phylogeny phy = new Phylogeny();
        phy.setRoot( root );
        phy.setRooted( true );
        phy.externalNodesHaveChanged();
        return phy;
    }

    private static boolean check( final boolean condition, final String message ) {
        if ( !condition ) {
            System.out.println( "  [NumberVsTipLabelTest] " + message );
        }
        return condition;
    }
}
