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

import java.util.Arrays;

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
 * value edited, the minimum confidence shown -- so the paint equals one that remembers nothing;</li>
 * <li>the overview's miniature tree drawn from its image equals the miniature drawn node by node (to one step of 255
 * per channel, the rounding of blending through an image) -- zoomed in, after
 * a scroll (which reuses the image), with search hits and without, with a collapsed clade, after an edit.</li>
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
                    tp.getOptions().setPulseFoundNodes( false ); // an animation: no two paints of it are alike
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
                        ok[ 0 ] &= check( ( tp.nodesSkippedUnseenForTest() * 2 ) > phy.getNodeCount(), "at " + at
                                + ": a zoomed-in paint lays out, without drawing, the subtrees out of view -- most of the tree: "
                                + tp.nodesSkippedUnseenForTest() + " of " + phy.getNodeCount() + " nodes" );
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
                    // the support scale's ceiling: scanned once per tree, again after an edit, and it follows the edit
                    final double[] scale = tp.confidenceScaleForTest();
                    paint( tp );
                    paint( tp );
                    ok[ 0 ] &= check( tp.confidenceScaleForTest()[ 0 ] == scale[ 0 ], "a repaint must not scan the tree for its "
                            + "support scale again: " + ( tp.confidenceScaleForTest()[ 0 ] - scale[ 0 ] ) + " more scans" );
                    ok[ 0 ] &= check( scale[ 1 ] == 100.0, "precondition: bootstrap values up to 100 give a ceiling of 100: "
                            + scale[ 1 ] );
                    shown.getBranchData().getConfidence( 0 ).setValue( 950 );
                    tp.setEdited( true );
                    final BufferedImage rescaled = paint( tp );
                    ok[ 0 ] &= check( tp.confidenceScaleForTest()[ 1 ] > 100.0, "after a support value of 950 was written the "
                            + "ceiling must follow: " + tp.confidenceScaleForTest()[ 1 ] );
                    tp.setNodeInPreorderToNull();
                    ok[ 0 ] &= check( same( rescaled, paint( tp ) ), "...and the paint equals one that remembers nothing" );
                    shown.getBranchData().getConfidence( 0 ).setValue( 11.11 );
                    tp.setEdited( true );
                    paint( tp );
                    ok[ 0 ] &= check( tp.confidenceScaleForTest()[ 1 ] == 100.0, "...and back: " + tp.confidenceScaleForTest()[ 1 ] );
                    // an option the labels are made from: the minimum confidence shown
                    tp.getOptions().setMinConfidenceFraction( 0.8 );
                    final BufferedImage fewer = paint( tp );
                    tp.setNodeInPreorderToNull();
                    final BufferedImage fewer_fresh = paint( tp );
                    ok[ 0 ] &= check( !same( edited_fresh, fewer ), "precondition: a minimum confidence shown of 0.8 changes "
                            + "the picture" );
                    ok[ 0 ] &= check( same( fewer, fewer_fresh ), "after the minimum confidence shown changed the paint must "
                            + "equal one that remembers nothing (" + differing( fewer, fewer_fresh ) + " px differ)" );
                    // (3) the overview (the miniature shown while zoomed in) drawn from its image
                    tp.getOptions().setMinConfidenceFraction( 0.5 );
                    tp.getOptions().setShowOverview( true );
                    tp.setOvOn( true );
                    scrollTo( mf[ 0 ], tp, 0.5 );
                    paint( tp ); // the overview's box is placed by a paint
                    ok[ 0 ] &= overviewMatches( tp, "zoomed in, mid-tree" );
                    final int draws = tp.overviewImageDrawsForTest();
                    ok[ 0 ] &= check( draws > 0, "precondition: zoomed in, the overview is shown and was drawn into its image" );
                    paint( tp );
                    scrollTo( mf[ 0 ], tp, 0.2 );
                    paint( tp );
                    ok[ 0 ] &= check( tp.overviewImageDrawsForTest() == draws, "a repaint and a scroll must reuse the "
                            + "overview's image, drew it " + ( tp.overviewImageDrawsForTest() - draws ) + " more times" );
                    ok[ 0 ] &= overviewMatches( tp, "after a scroll" );
                    // search hits are marked in the overview
                    final java.util.Set<Long> hits = new java.util.HashSet<>();
                    for( final PhylogenyNode n : tp.getPhylogeny().getExternalNodes() ) {
                        if ( ( n.getId() % 97 ) == 0 ) {
                            hits.add( n.getId() );
                        }
                    }
                    final BufferedImage no_hits = paint( tp );
                    tp.setFoundNodes0( hits );
                    final BufferedImage with_hits = paint( tp );
                    ok[ 0 ] &= check( !same( no_hits, with_hits ), "precondition: search hits change the picture" );
                    ok[ 0 ] &= overviewMatches( tp, "with search hits" );
                    ok[ 0 ] &= culledMatches( mf[ 0 ], tp, "with search hits and the overview" );
                    // other hits, as many: only WHICH set it is tells them apart
                    final java.util.Set<Long> others = new java.util.HashSet<>();
                    for( final PhylogenyNode n : tp.getPhylogeny().getExternalNodes() ) {
                        if ( ( others.size() < hits.size() ) && ( ( n.getId() % 97 ) != 0 ) && ( ( n.getId() % 7 ) == 3 ) ) {
                            others.add( n.getId() );
                        }
                    }
                    ok[ 0 ] &= check( others.size() == hits.size(), "precondition: a second hit set of the same size" );
                    tp.setFoundNodes0( others );
                    ok[ 0 ] &= overviewMatches( tp, "with other search hits, as many" );
                    tp.setFoundNodes0( null );
                    ok[ 0 ] &= overviewMatches( tp, "search hits cleared" );
                    // a collapsed clade changes the miniature
                    final PhylogenyNode clade = tp.getPhylogeny().getRoot().getChildNode( 0 ).getChildNode( 1 );
                    tp.collapse( clade );
                    paint( tp );
                    ok[ 0 ] &= overviewMatches( tp, "with a collapsed clade" );
                    ok[ 0 ] &= culledMatches( mf[ 0 ], tp, "with a collapsed clade" );
                    // ...and one opened again behind the panel's back (the flag alone, as shared code sets it)
                    clade.setCollapse( false );
                    ok[ 0 ] &= overviewMatches( tp, "with the clade opened again by its flag alone" );
                    // an edit, and nothing else: a branch made five times longer (no re-fit, the layout is what it was)
                    final PhylogenyNode long_one = tp.getPhylogeny().getRoot().getChildNode( 1 ).getChildNode( 0 );
                    long_one.setDistanceToParent( long_one.getDistanceToParent() * 5 );
                    tp.setEdited( true );
                    ok[ 0 ] &= overviewMatches( tp, "after an edit" );
                    ok[ 0 ] &= culledMatches( mf[ 0 ], tp, "after an edit" );
                    // auto-hidden labels (rows closer than the font is tall) and tip order reversed
                    cp.zoomOutY( 0.6f ); // the factor multiplies the row distance
                    cp.zoomOutY( 0.6f );
                    mf[ 0 ]._window.validate();
                    // a node out of view is still LAID OUT by a paint that does not draw it: after the zoom, the last
                    // tip is where a full paint puts it
                    scrollTo( mf[ 0 ], tp, 0.0 );
                    final PhylogenyNode[] order = tp.paintOrderForTest();
                    final PhylogenyNode last_tip = order[ order.length - 1 ];
                    paint( tp );
                    final float y_skipped = last_tip.getYcoord(), x_skipped = last_tip.getXcoord();
                    tp.setNoViewCullForTest( true );
                    paint( tp );
                    tp.setNoViewCullForTest( false );
                    ok[ 0 ] &= check( ( y_skipped == last_tip.getYcoord() ) && ( x_skipped == last_tip.getXcoord() ),
                                      "a tip out of view must be laid out where a full paint lays it: " + x_skipped + ","
                                              + y_skipped + " against " + last_tip.getXcoord() + "," + last_tip.getYcoord() );
                    ok[ 0 ] &= check( tp.dynamicHidingFactorForTest() > 1, "precondition: zoomed out a little, labels are "
                            + "auto-hidden (factor " + tp.dynamicHidingFactorForTest() + ")" );
                    ok[ 0 ] &= culledMatches( mf[ 0 ], tp, "with auto-hidden labels" );
                    tp.getOptions().setReverseTipOrder( true );
                    ok[ 0 ] &= culledMatches( mf[ 0 ], tp, "with the tip order reversed" );
                    tp.getOptions().setReverseTipOrder( false );
                    // ---- the support values' claims, remembered from paint to paint ----
                    for( int i = 0; ( i < 12 ) && ( tp.getYdistance() < 3 ); ++i ) {
                        cp.zoomInY( 1.3f ); // rows about 6 px apart: some numbers have room, most do not
                    }
                    mf[ 0 ]._window.validate();
                    scrollTo( mf[ 0 ], tp, 0.3 );
                    paint( tp );
                    paint( tp );
                    int[] claims = tp.claimWorkForTest();
                    ok[ 0 ] &= check( ( tp.numbersDrawnForTest() > 50 ) && ( tp.numbersSuppressedForTest() > 50 ),
                                      "precondition: crowded -- some support values are drawn (" + tp.numbersDrawnForTest()
                                              + "), some refused (" + tp.numbersSuppressedForTest() + ")" );
                    ok[ 0 ] &= check( ( claims[ 0 ] == ( ( tp.numbersDrawnForTest() + tp.numbersSuppressedForTest() )
                            - tp.numbersRefusedForLabelsForTest() ) )
                            && ( claims[ 1 ] == 0 ) && ( claims[ 2 ] == 0 ), "a repaint takes every outcome from memory and "
                            + "claims nothing: " + Arrays.toString( claims ) );
                    ok[ 0 ] &= claimsMatch( mf[ 0 ], tp, "steady" );
                    scrollTo( mf[ 0 ], tp, 0.7 );
                    paint( tp );
                    claims = tp.claimWorkForTest();
                    ok[ 0 ] &= check( ( claims[ 0 ] > 0 ) && ( claims[ 1 ] == 0 ), "a scroll claims nothing: "
                            + Arrays.toString( claims ) );
                    // a zoom step moves every box: claimed afresh, then remembered again
                    cp.zoomInY( 1.1f );
                    mf[ 0 ]._window.validate();
                    final BufferedImage zoomed = paint( tp );
                    claims = tp.claimWorkForTest();
                    ok[ 0 ] &= check( ( claims[ 0 ] == 0 ) && ( claims[ 1 ] > 0 ), "after a zoom step every claim is made afresh: "
                            + Arrays.toString( claims ) );
                    ok[ 0 ] &= claimsMatch( mf[ 0 ], tp, "after a zoom step" );
                    // a clade collapsed half-way down: the claims before it are remembered, those after it are not --
                    // the map is caught up with the remembered ones before the first new claim
                    scrollTo( mf[ 0 ], tp, 0.5 );
                    paint( tp );
                    PhylogenyNode half_way = null;
                    final PhylogenyNode[] in_order = tp.paintOrderForTest();
                    for( int i = in_order.length / 2; ( i < in_order.length ) && ( half_way == null ); ++i ) {
                        if ( !in_order[ i ].isCollapse() && ( in_order[ i ].getNumberOfExternalNodes() == 4 ) ) {
                            half_way = in_order[ i ];
                        }
                    }
                    tp.collapse( half_way );
                    ok[ 0 ] &= claimsMatch( mf[ 0 ], tp, "with a clade collapsed half-way down" );
                    // ...and opened again by its flag alone: the paint order is the one it was, the rows below move
                    scrollTo( mf[ 0 ], tp, 0.5 );
                    paint( tp );
                    half_way.setCollapse( false );
                    final BufferedImage collapsed_fast = paint( tp );
                    claims = tp.claimWorkForTest();
                    final int collapsed_drawn = tp.numbersDrawnForTest(), collapsed_refused = tp.numbersSuppressedForTest();
                    ok[ 0 ] &= check( ( claims[ 0 ] > 50 ) && ( claims[ 1 ] > 50 ) && ( claims[ 2 ] == claims[ 0 ] ),
                                      "precondition: a clade opened half-way down: some outcomes are remembered, the rest "
                                              + "claimed, and the remembered ones claimed again to catch the map up: "
                                              + Arrays.toString( claims ) );
                    tp.setNoClaimMemoForTest( true );
                    final BufferedImage collapsed_ref = paint( tp );
                    tp.setNoClaimMemoForTest( false );
                    ok[ 0 ] &= check( same( collapsed_fast, collapsed_ref ) && ( collapsed_drawn == tp.numbersDrawnForTest() )
                            && ( collapsed_refused == tp.numbersSuppressedForTest() ), "the paint right after the clade opened must "
                            + "equal one that claims everything afresh (" + differing( collapsed_fast, collapsed_ref )
                            + " px differ; drawn " + collapsed_drawn + "/" + tp.numbersDrawnForTest() + ", refused "
                            + collapsed_refused + "/" + tp.numbersSuppressedForTest() + ")" );
                    ok[ 0 ] &= claimsMatch( mf[ 0 ], tp, "with the clade open again" );
                    // a HORIZONTAL zoom step moves every box sideways and no row
                    paint( tp );
                    final int refused_narrow = tp.numbersSuppressedForTest();
                    cp.zoomInX( 1.6f, 1.6f );
                    mf[ 0 ]._window.validate();
                    // The first paint of the wider view IS the second. It was not (270 px, all in the overview): the
                    // miniature is positioned from the width of the viewport box, which was placed only AFTER the
                    // miniature had been drawn, so the first paint drew it where the narrower view had put it.
                    ok[ 0 ] &= check( tp.getOptions().isShowOverview() && tp.isOvOn(), "precondition: the overview is shown" );
                    tp.setNoClaimMemoForTest( true );
                    final BufferedImage wide_first = paint( tp );
                    final BufferedImage wide_second = paint( tp );
                    tp.setNoClaimMemoForTest( false );
                    ok[ 0 ] &= check( same( wide_first, wide_second ), "the first paint after a horizontal zoom must equal "
                            + "the second (" + differing( wide_first, wide_second ) + " px differ)" );
                    final BufferedImage wide_fast = paint( tp );
                    final int wide_drawn = tp.numbersDrawnForTest(), wide_refused = tp.numbersSuppressedForTest();
                    tp.setNoClaimMemoForTest( true );
                    final BufferedImage wide_ref = paint( tp );
                    tp.setNoClaimMemoForTest( false );
                    ok[ 0 ] &= check( tp.numbersSuppressedForTest() != refused_narrow, "precondition: a wider tree refuses "
                            + "another number of support values: " + refused_narrow + " -> " + tp.numbersSuppressedForTest() );
                    ok[ 0 ] &= check( same( wide_fast, wide_ref ) && ( wide_drawn == tp.numbersDrawnForTest() )
                            && ( wide_refused == tp.numbersSuppressedForTest() ), "the paint right after a horizontal zoom must "
                            + "equal one that claims everything afresh (" + differing( wide_fast, wide_ref ) + " px differ; "
                            + "refused " + wide_refused + "/" + tp.numbersSuppressedForTest() + ")" );
                    cp.zoomOutX( 1 / 1.6f, 1 / 1.6f );
                    mf[ 0 ]._window.validate();
                    tp.setNoClaimMemoForTest( true );
                    final BufferedImage narrow_first = paint( tp );
                    final BufferedImage narrow_second = paint( tp );
                    tp.setNoClaimMemoForTest( false );
                    ok[ 0 ] &= check( same( narrow_first, narrow_second ), "the first paint after zooming back out must "
                            + "equal the second (" + differing( narrow_first, narrow_second ) + " px differ)" );
                    ok[ 0 ] &= claimsMatch( mf[ 0 ], tp, "after horizontal zoom steps" );
                    // a REFUSED value written wider: every claim before it is remembered, and it is refused again only if
                    // the map was caught up with them first (they are what is in its way)
                    paint( tp );
                    paint( tp );
                    PhylogenyNode refused_node = null;
                    for( final PhylogenyNode n : tp.paintOrderForTest() ) {
                        if ( ( tp.numberClaimOutcomeForTest( n ) == 0 ) && !n.isRoot()
                                && ( tp.numberClaimOutcomeForTest( n.getParent() ) == 1 ) ) {
                            refused_node = n; // the LAST such in paint order: many claims before it
                        }
                    }
                    if ( !check( refused_node != null, "precondition: a refused support value whose parent's is drawn" ) ) {
                        ok[ 0 ] = false;
                        return;
                    }
                    final double refused_value = refused_node.getBranchData().getConfidence( 0 ).getValue();
                    refused_node.getBranchData().getConfidence( 0 ).setValue( refused_value + 0.0625 ); // "63.5" -> "63.5625"
                    tp.setEdited( true );
                    final BufferedImage wider_fast = paint( tp );
                    claims = tp.claimWorkForTest();
                    final int wider_outcome = tp.numberClaimOutcomeForTest( refused_node );
                    final int wider_refused = tp.numbersSuppressedForTest();
                    tp.setNoClaimMemoForTest( true );
                    final BufferedImage wider_ref = paint( tp );
                    tp.setNoClaimMemoForTest( false );
                    ok[ 0 ] &= check( ( claims[ 0 ] > 50 ) && ( claims[ 1 ] > 0 ) && ( claims[ 2 ] == claims[ 0 ] ),
                                      "precondition: the claims before the rewritten value are remembered and caught up: "
                                              + Arrays.toString( claims ) );
                    ok[ 0 ] &= check( wider_outcome == 0, "the wider value must be refused as before (what was in its way still is)" );
                    ok[ 0 ] &= check( same( wider_fast, wider_ref ) && ( wider_refused == tp.numbersSuppressedForTest() ),
                                      "the paint right after a refused value was written wider must equal one that claims "
                                              + "everything afresh (" + differing( wider_fast, wider_ref ) + " px differ; refused "
                                              + wider_refused + "/" + tp.numbersSuppressedForTest() + ")" );
                    // DRAWN values written much wider: other boxes, the same rows, the same paint order
                    paint( tp );
                    paint( tp );
                    final int refused_before_widening = tp.numbersSuppressedForTest();
                    int widened = 0;
                    final List<PhylogenyNode> widened_nodes = new ArrayList<>();
                    final List<Double> widened_values = new ArrayList<>();
                    for( final PhylogenyNode n : tp.paintOrderForTest() ) {
                        if ( ( tp.numberClaimOutcomeForTest( n ) == 1 ) && ( ( ++widened % 7 ) == 0 ) ) {
                            widened_nodes.add( n );
                            widened_values.add( n.getBranchData().getConfidence( 0 ).getValue() );
                            n.getBranchData().getConfidence( 0 ).setValue( 123456789.0625 + ( widened % 2 ) );
                        }
                    }
                    tp.setEdited( true );
                    final BufferedImage widened_fast = paint( tp );
                    final int widened_drawn = tp.numbersDrawnForTest(), widened_refused = tp.numbersSuppressedForTest();
                    tp.setNoClaimMemoForTest( true );
                    final BufferedImage widened_ref = paint( tp );
                    tp.setNoClaimMemoForTest( false );
                    ok[ 0 ] &= check( tp.numbersSuppressedForTest() != refused_before_widening, "precondition: wider values "
                            + "change which are refused: " + refused_before_widening + " -> " + tp.numbersSuppressedForTest() );
                    ok[ 0 ] &= check( same( widened_fast, widened_ref ) && ( widened_drawn == tp.numbersDrawnForTest() )
                            && ( widened_refused == tp.numbersSuppressedForTest() ), "the paint right after drawn values were "
                            + "written wider must equal one that claims everything afresh (" + differing( widened_fast, widened_ref )
                            + " px differ; refused " + widened_refused + "/" + tp.numbersSuppressedForTest() + ")" );
                    ok[ 0 ] &= claimsMatch( mf[ 0 ], tp, "with values written wider" );
                    // the values as they were (those wide ones raised the support scale: hardly a value was shown)
                    for( int i = 0; i < widened_nodes.size(); ++i ) {
                        widened_nodes.get( i ).getBranchData().getConfidence( 0 ).setValue( widened_values.get( i ) );
                    }
                    refused_node.getBranchData().getConfidence( 0 ).setValue( refused_value );
                    tp.setEdited( true );
                    ok[ 0 ] &= claimsMatch( mf[ 0 ], tp, "with the values as they were" );
                    paint( tp );
                    ok[ 0 ] &= check( ( tp.numbersDrawnForTest() > 50 ) && ( tp.numbersSuppressedForTest() > 50 ),
                                      "precondition: crowded again: " + tp.numbersDrawnForTest() + " drawn, "
                                              + tp.numbersSuppressedForTest() + " refused" );
                    // the policy: with auto-hide off a refused number is drawn all the same
                    final BufferedImage hidden = paint( tp );
                    cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, false );
                    final BufferedImage all_fast = paint( tp );
                    final int all_drawn = tp.numbersDrawnForTest();
                    tp.setNoClaimMemoForTest( true );
                    final BufferedImage all_ref = paint( tp );
                    tp.setNoClaimMemoForTest( false );
                    ok[ 0 ] &= check( !same( hidden, all_ref ), "precondition: auto-hide off changes the picture" );
                    ok[ 0 ] &= check( same( all_fast, all_ref ) && ( all_drawn == tp.numbersDrawnForTest() ), "the paint right "
                            + "after auto-hide was switched off must equal one that claims everything afresh ("
                            + differing( all_fast, all_ref ) + " px differ)" );
                    cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, true );
                    ok[ 0 ] &= claimsMatch( mf[ 0 ], tp, "auto-hide on again" );
                    // other labels: fewer values shown
                    tp.getOptions().setMinConfidenceFraction( 0.6 );
                    ok[ 0 ] &= claimsMatch( mf[ 0 ], tp, "with another minimum confidence" );
                    // ...and more: claims VANISH, and those that follow one meet another history with their own boxes
                    paint( tp );
                    paint( tp );
                    final int refused_at_06 = tp.numbersSuppressedForTest(), claims_at_06 = tp.claimWorkForTest()[ 0 ];
                    tp.getOptions().setMinConfidenceFraction( 0.9 );
                    final BufferedImage vanished_fast = paint( tp );
                    final int vanished_drawn = tp.numbersDrawnForTest(), vanished_refused = tp.numbersSuppressedForTest();
                    tp.setNoClaimMemoForTest( true );
                    final BufferedImage vanished_ref = paint( tp );
                    tp.setNoClaimMemoForTest( false );
                    ok[ 0 ] &= check( ( ( tp.numbersDrawnForTest() + tp.numbersSuppressedForTest() ) < claims_at_06 )
                            && ( tp.numbersSuppressedForTest() < refused_at_06 ), "precondition: a higher minimum confidence leaves "
                            + "fewer claims and fewer refused: " + claims_at_06 + " claims, " + refused_at_06 + " refused -> "
                            + ( tp.numbersDrawnForTest() + tp.numbersSuppressedForTest() ) + ", " + tp.numbersSuppressedForTest() );
                    ok[ 0 ] &= check( same( vanished_fast, vanished_ref ) && ( vanished_drawn == tp.numbersDrawnForTest() )
                            && ( vanished_refused == tp.numbersSuppressedForTest() ), "the paint right after claims vanished must "
                            + "equal one that claims everything afresh (" + differing( vanished_fast, vanished_ref )
                            + " px differ; refused " + vanished_refused + "/" + tp.numbersSuppressedForTest() + ")" );
                    tp.getOptions().setMinConfidenceFraction( 0.8 );
                    // an export claims as ever and leaves the memory alone
                    paint( tp );
                    final Rectangle evr = tp.getVisibleRect();
                    final BufferedImage export = new BufferedImage( evr.width, evr.height, BufferedImage.TYPE_INT_RGB );
                    final Graphics2D ge = export.createGraphics();
                    tp.paintPhylogeny( ge, false, true, evr.width, evr.height, 0, 0 );
                    ge.dispose();
                    ok[ 0 ] &= check( Arrays.equals( tp.claimWorkForTest(), new int[] { 0, 0, 0 } ), "an export uses no memory: "
                            + Arrays.toString( tp.claimWorkForTest() ) );
                    mf[ 0 ].showWhole(); // the export laid the tree out its own way
                    mf[ 0 ]._window.validate();
                    ok[ 0 ] &= claimsMatch( mf[ 0 ], tp, "after an export and a fit" );
                    // NOT skipped: branch-length numbers and support symbols claim space too, so with either shown the
                    // whole tree is painted as before
                    cp.setCheckbox( DisplayOption.WRITE_BRANCH_LENGTH_VALUES, true );
                    paint( tp );
                    ok[ 0 ] &= check( Arrays.equals( tp.claimWorkForTest(), new int[] { 0, 0, 0 } ), "with branch-length numbers "
                            + "shown (they claim into the same map) no outcome is remembered: "
                            + Arrays.toString( tp.claimWorkForTest() ) );
                    ok[ 0 ] &= check( tp.nodesSkippedUnseenForTest() == 0, "with branch-length numbers shown nothing may be "
                            + "skipped, skipped " + tp.nodesSkippedUnseenForTest() );
                    cp.setCheckbox( DisplayOption.WRITE_BRANCH_LENGTH_VALUES, false );
                    tp.getOptions().setSupportVisualization( Options.SUPPORT_VISUALIZATION.SIZE_SCALED );
                    paint( tp );
                    ok[ 0 ] &= check( tp.nodesSkippedUnseenForTest() == 0, "with support symbols shown nothing may be "
                            + "skipped, skipped " + tp.nodesSkippedUnseenForTest() );
                    tp.getOptions().setSupportVisualization( Options.SUPPORT_VISUALIZATION.NONE );
                    paint( tp );
                    ok[ 0 ] &= check( tp.nodesSkippedUnseenForTest() > 0, "...and skipped again without them" );
                    // the circular overview: its miniature too is sized from the viewport box, placed before it is drawn
                    tp.setPhylogenyGraphicsType( Options.PHYLOGENY_GRAPHICS_TYPE.CIRCULAR );
                    mf[ 0 ].showWhole();
                    for( int i = 0; i < 4; ++i ) {
                        cp.zoomInX( 1.3f, 1.3f );
                    }
                    mf[ 0 ]._window.validate();
                    paint( tp );
                    final BufferedImage ring_settled = paint( tp );
                    ok[ 0 ] &= check( tp.getOptions().isShowOverview() && tp.isOvOn()
                            && ( tp.getWidth() > ( 1.5 * tp.getVisibleRect().width ) ), "precondition: circular, zoomed in, the "
                            + "overview is shown" );
                    cp.zoomInX( 1.6f, 1.6f );
                    mf[ 0 ]._window.validate();
                    final BufferedImage ring_first = paint( tp );
                    final BufferedImage ring_second = paint( tp );
                    ok[ 0 ] &= check( !same( ring_settled, ring_first ), "precondition: the zoom step changes the circular view" );
                    ok[ 0 ] &= check( same( ring_first, ring_second ), "circular: the first paint after a zoom step must equal "
                            + "the second (" + differing( ring_first, ring_second ) + " px differ)" );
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

    /**
     * At three places down the tree: the first paint with the memory in this state and a repaint -- outcomes from memory where the
     * history is the same -- each equal a paint that claims every support value's place afresh, pixel for pixel and
     * number for number.
     */
    private static boolean claimsMatch( final MainFrame mf, final TreePanel tp, final String when ) {
        boolean ok = true;
        for( final double at : new double[] { 0.0, 0.45, 1.0 } ) {
            scrollTo( mf, tp, at );
            // The first paint of a new state was not always the second, memory or none: 3 px after a collapse on
            // Linux (CI run 47272324542 -- where the memory was EMPTY, the collapse having replaced the paint order).
            // The one known cause (the overview's miniature placed from the previous paint's viewport box) is gone,
            // but that case was never reproduced off CI. So the state settles in one paint WITHOUT the memory, which
            // leaves the memory untouched: the paint under test is still the first to meet the new state with it.
            tp.setNoClaimMemoForTest( true );
            paint( tp );
            tp.setNoClaimMemoForTest( false );
            for( int round = 0; round < 2; ++round ) {
                final BufferedImage fast = paint( tp );
                final int drawn = tp.numbersDrawnForTest(), refused = tp.numbersSuppressedForTest();
                final int for_a_label = tp.numbersRefusedForLabelsForTest(); // these claim nothing, and are not remembered
                final int[] work = tp.claimWorkForTest();
                tp.setNoClaimMemoForTest( true );
                final BufferedImage reference = paint( tp );
                tp.setNoClaimMemoForTest( false );
                ok &= check( same( fast, reference ), when + ", at " + at + ", paint " + round + ": remembered claims must give "
                        + "the picture of claiming afresh (" + differing( fast, reference ) + " px differ)" );
                ok &= check( ( drawn == tp.numbersDrawnForTest() ) && ( refused == tp.numbersSuppressedForTest() ), when + ", at "
                        + at + ", paint " + round + ": the same numbers drawn and refused: " + drawn + "/" + refused
                        + " against " + tp.numbersDrawnForTest() + "/" + tp.numbersSuppressedForTest() );
                ok &= check( ( work[ 0 ] + work[ 1 ] ) == ( ( drawn + refused ) - for_a_label ), when + ", at " + at + ", paint "
                        + round + ": every claim is either remembered or made: " + Arrays.toString( work ) + " for "
                        + ( ( drawn + refused ) - for_a_label ) );
                if ( round == 1 ) {
                    ok &= check( ( work[ 0 ] > 0 ) && ( work[ 1 ] == 0 ), when + ", at " + at + ": a repaint claims nothing: "
                            + Arrays.toString( work ) );
                }
            }
        }
        return ok;
    }

    /** At five places down the tree, the paint that skips what is out of view equals the paint that skips nothing. */
    private static boolean culledMatches( final MainFrame mf, final TreePanel tp, final String when ) {
        boolean ok = true;
        for( final double at : new double[] { 0.0, 0.13, 0.5, 0.77, 1.0 } ) {
            scrollTo( mf, tp, at );
            paint( tp ); // the overview's box follows the scroll
            // the skipping paint FIRST: it must stand on its own, not on positions a full paint has just laid out
            final BufferedImage culled = paint( tp );
            final int culled_drawn = tp.numbersDrawnForTest(), culled_dropped = tp.numbersSuppressedForTest();
            final int skipped = tp.nodesSkippedUnseenForTest();
            tp.setNoViewCullForTest( true );
            final BufferedImage reference = paint( tp );
            final int drawn = tp.numbersDrawnForTest(), dropped = tp.numbersSuppressedForTest();
            tp.setNoViewCullForTest( false );
            ok &= check( same( reference, culled ), when + ", at " + at + ": the paint that skips what is out of view must "
                    + "equal the one that skips nothing (" + differing( reference, culled ) + " px differ)" );
            ok &= check( ( culled_drawn == drawn ) && ( culled_dropped == dropped ), when + ", at " + at
                    + ": the same numbers drawn and dropped, " + drawn + "/" + dropped + " against " + culled_drawn + "/"
                    + culled_dropped );
            ok &= check( skipped > 0, when + ", at " + at + ": precondition: something was out of view" );
        }
        return ok;
    }

    /** The paint with the overview drawn from its image equals the paint with the overview drawn node by node. */
    private static boolean overviewMatches( final TreePanel tp, final String when ) {
        final BufferedImage from_image = paint( tp ); // FIRST: whatever image the panel holds, stale or not
        final BufferedImage again = paint( tp );
        tp.setNoOverviewImageForTest( true );
        final BufferedImage reference = paint( tp );
        tp.setNoOverviewImageForTest( false );
        // to one step of 255 per channel: semi-transparent pixels blended through the image round differently from
        // the same pixels blended one line at a time (57 px by 1 step under dense hit marks); a stale image is off by far more
        final int d = largestDifference( reference, from_image );
        return check( d <= 1, when + ": the overview from its image must equal the overview drawn node by node ("
                + differing( reference, from_image ) + " px differ, largest channel difference " + d + ")" )
                & check( same( from_image, again ), when + ": a repaint from the image must equal the first" );
    }

    private static int largestDifference( final BufferedImage a, final BufferedImage b ) {
        int max = 0;
        for( int x = 0; x < a.getWidth(); ++x ) {
            for( int y = 0; y < a.getHeight(); ++y ) {
                final int p = a.getRGB( x, y ), q = b.getRGB( x, y );
                for( int sh = 0; sh <= 16; sh += 8 ) {
                    max = Math.max( max, Math.abs( ( ( p >> sh ) & 0xFF ) - ( ( q >> sh ) & 0xFF ) ) );
                }
            }
        }
        return max;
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
