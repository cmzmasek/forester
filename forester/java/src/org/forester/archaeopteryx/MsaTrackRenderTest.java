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
import java.awt.image.BufferedImage;
import java.io.File;

import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.Sequence;

/**
 * Integration test for the SEQUENCE-ALIGNMENT track: on a real {@link MainFrame}/{@link TreePanel} it renders a tree
 * whose tips carry aligned molecular sequences and checks the alignment draws colored residue cells right of the labels
 * in the rectangular root-left layout, draws NONE in the vertical/circular layouts (approved parity exception), reserves
 * horizontal width so the pane scrolls, and embeds the cells in a VECTOR export. No-op on a headless box.
 */
public final class MsaTrackRenderTest {

    private static final String[] ALIGN = { "MKQLEDPFGH-WYVAST", "MKQIEDPFGY-WYVAST", "LRQMEDANGH-WFVCST",
            "MK-LEDPFGH-WYVAGT" };

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "MsaTrackRender: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        try {
            final Phylogeny phy = alignedTree();
            final Configuration conf = new Configuration();
            final MainFrame[] mf = new MainFrame[ 1 ];
            SwingUtilities.invokeAndWait(
                    () -> mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, conf, "msa" ) );
            // a tree opens WITHOUT its alignment (Christian, 2026-12-04): shown here as a user shows it, by the checkbox
            SwingUtilities.invokeAndWait( () -> mf[ 0 ].getMainPanel().getControlPanel().setCheckbox( DisplayOption.SHOW_MSA, true ) );
            final boolean[] ok = { true };
            final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
            SwingUtilities.invokeAndWait( () -> {
                tp.getOptions().setGraphicsExportWhiteBackground( true );
                tp.getOptions().setShowOverview( false );
                tp.setOvOn( false );
                tp.getOptions().setMsaColumnWidth( 10 );
            } );

            // (1) alignment colors appear right of the labels in root-left, and NOT in vertical / circular
            checkLayout( mf[ 0 ], tp, ok, "root-left", Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR,
                    Options.TREE_ORIENTATION.ROOT_LEFT, 760, 460, true );
            checkLayout( mf[ 0 ], tp, ok, "root-top", Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR,
                    Options.TREE_ORIENTATION.ROOT_TOP, 600, 600, false );
            checkLayout( mf[ 0 ], tp, ok, "circular", Options.PHYLOGENY_GRAPHICS_TYPE.CIRCULAR,
                    Options.TREE_ORIENTATION.ROOT_LEFT, 600, 600, false );

            // (2) showing the alignment reserves horizontal width (so the JScrollPane can scroll to it)
            SwingUtilities.invokeAndWait( () -> {
                tp.setPhylogenyGraphicsType( Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
                tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_LEFT );
                tp.setSize( 760, 460 );
                tp.setShowMsa( false );
                tp.resetPreferredSize();
                final int off = tp.getPreferredSize().width;
                tp.setShowMsa( true );
                tp.resetPreferredSize();
                final int on = tp.getPreferredSize().width;
                if ( on <= off ) {
                    fail( ok, "the alignment must widen the reserved/preferred width (" + off + " -> " + on + ")" );
                }
                // the column ruler reserves a bottom band in root-left, none when off
                if ( tp.msaRulerReserveForTest() <= 0 ) {
                    fail( ok, "the MSA column ruler must reserve a bottom band when shown in root-left" );
                }
                tp.setShowMsa( false );
                if ( tp.msaRulerReserveForTest() != 0 ) {
                    fail( ok, "the MSA column ruler must reserve nothing when the alignment is hidden" );
                }
                tp.setShowMsa( true );
            } );
            // nice tick step: ~5-8 ticks across the visible span (1/2/5 x 10^k)
            if ( ( TreePanel.niceColumnStepForTest( 30 ) != 5 ) || ( TreePanel.niceColumnStepForTest( 300 ) != 50 )
                    || ( TreePanel.niceColumnStepForTest( 6 ) != 1 ) ) {
                fail( ok, "niceColumnStep should give ~5-8 ticks (30->5, 300->50, 6->1), got "
                        + TreePanel.niceColumnStepForTest( 30 ) + "/" + TreePanel.niceColumnStepForTest( 300 ) + "/"
                        + TreePanel.niceColumnStepForTest( 6 ) );
            }

            // (2b) an alignment wider than its window is SCROLLABLE, and panning the column offset changes what renders
            SwingUtilities.invokeAndWait( () -> {
                tp.setPhylogenyGraphicsType( Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
                tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_LEFT );
                tp.setShowMsa( true );
                tp.getOptions().setMsaColumnWidth( 40 ); // wide cells -> the 34-col alignment exceeds its window
                tp.setPreferredSize( new java.awt.Dimension( 560, 460 ) );
                tp.setSize( 560, 460 );
                mf[ 0 ].showWhole();
                tp.calcParametersForPainting( 560, 460 );
                if ( !tp.isMsaScrollableForTest() ) {
                    fail( ok, "a wide-cell alignment must be scrollable (window narrower than the alignment)" );
                }
                if ( tp.getMsaVisibleColumnsForTest() >= ALIGN[ 0 ].length() ) {
                    fail( ok, "the window must show fewer columns than the alignment total" );
                }
                tp.setMsaColumnOffset( 0 );
                final BufferedImage a = AptxUtil.renderPhylogenyToImage( 560, 460, tp, tp.getOptions(), false, 1, false );
                tp.setMsaColumnOffset( 18 );
                final BufferedImage b = AptxUtil.renderPhylogenyToImage( 560, 460, tp, tp.getOptions(), false, 1, false );
                if ( !imagesDiffer( a, b ) ) {
                    fail( ok, "panning the alignment offset must change which columns render" );
                }
                tp.getOptions().setMsaColumnWidth( 10 );
                tp.setMsaColumnOffset( 0 );
            } );

            // (3) a VECTOR export embeds the residue cells (<rect> elements)
            SwingUtilities.invokeAndWait( () -> {
                try {
                    tp.setPhylogenyGraphicsType( Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
                    tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_LEFT );
                    tp.setShowMsa( true );
                    tp.setPreferredSize( new java.awt.Dimension( 900, 460 ) );
                    tp.setSize( 900, 460 );
                    mf[ 0 ].showWhole();
                    tp.calcParametersForPainting( 900, 460 );
                    final File dir = java.nio.file.Files.createTempDirectory( "aptx-msa" ).toFile();
                    dir.deleteOnExit();
                    final File svg = new File( dir, "out.svg" );
                    VectorGraphicsExporter.writePhylogenyToVectorGraphicsFile( svg.getAbsolutePath(), tp, 900, 460,
                            VectorGraphicsExporter.Format.SVG, true, true );
                    final String content = new String( java.nio.file.Files.readAllBytes( svg.toPath() ), "UTF-8" );
                    final int rects = content.split( "<rect", -1 ).length - 1;
                    if ( rects < 20 ) {
                        fail( ok, "the SVG export must embed the alignment cells (>=20 <rect>), got " + rects );
                    }
                }
                catch ( final Exception e ) {
                    e.printStackTrace();
                    fail( ok, "SVG export threw: " + e.getMessage() );
                }
            } );

            // (4) a gap draws a faint line (not blank), so the alignment's extent is visible: the all-gap column in
            // ALIGN (index 10) adds faint-gray ink when the alignment is shown
            final int[] gap_off = { 0 }, gap_on = { 0 };
            SwingUtilities.invokeAndWait( () -> {
                tp.setPhylogenyGraphicsType( Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
                tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_LEFT );
                tp.getOptions().setMsaColumnWidth( 12 );
                tp.setPreferredSize( new java.awt.Dimension( 760, 460 ) );
                tp.setSize( 760, 460 );
                mf[ 0 ].showWhole();
                tp.calcParametersForPainting( 760, 460 );
                tp.setShowMsa( false );
                gap_off[ 0 ] = countFaintGray(
                        AptxUtil.renderPhylogenyToImage( 760, 460, tp, tp.getOptions(), false, 1, false ) );
                tp.setShowMsa( true );
                gap_on[ 0 ] = countFaintGray(
                        AptxUtil.renderPhylogenyToImage( 760, 460, tp, tp.getOptions(), false, 1, false ) );
            } );
            if ( gap_on[ 0 ] <= ( gap_off[ 0 ] + 30 ) ) {
                fail( ok, "gaps must draw a faint line (" + gap_off[ 0 ] + " -> " + gap_on[ 0 ] + ")" );
            }

            // (5) the real start/end boundary lines show ONLY at the true edges, so a true edge is distinguishable
            // from a scroll cutoff (fits -> both; offset 0 -> start only; a middle offset -> neither; the end -> end only)
            SwingUtilities.invokeAndWait( () -> {
                tp.setPhylogenyGraphicsType( Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
                tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_LEFT );
                tp.setShowMsa( true );
                final int total = ALIGN[ 0 ].length();
                // (a) the whole alignment FITS -> both boundaries bracket it
                tp.getOptions().setMsaColumnWidth( 6 );
                tp.setPreferredSize( new java.awt.Dimension( 900, 460 ) );
                tp.setSize( 900, 460 );
                mf[ 0 ].showWhole();
                tp.calcParametersForPainting( 900, 460 );
                tp.setMsaColumnOffset( 0 );
                if ( !tp.isMsaScrollableForTest()
                        && ( !tp.msaStartBoundaryVisibleForTest() || !tp.msaEndBoundaryVisibleForTest() ) ) {
                    fail( ok, "a fully-visible alignment must show BOTH start and end boundary lines" );
                }
                // (b) narrow the window so it scrolls, then check the boundary logic at the edges vs the middle
                tp.getOptions().setMsaColumnWidth( 40 );
                tp.setSize( 700, 460 );
                mf[ 0 ].showWhole();
                tp.calcParametersForPainting( 700, 460 );
                if ( tp.isMsaScrollableForTest() ) {
                    final int vis = tp.getMsaVisibleColumnsForTest();
                    final int maxoff = total - vis;
                    tp.setMsaColumnOffset( 0 );
                    if ( !tp.msaStartBoundaryVisibleForTest() || tp.msaEndBoundaryVisibleForTest() ) {
                        fail( ok, "at the start only the START boundary must show" );
                    }
                    tp.setMsaColumnOffset( maxoff );
                    if ( tp.msaStartBoundaryVisibleForTest() || !tp.msaEndBoundaryVisibleForTest() ) {
                        fail( ok, "at the end only the END boundary must show" );
                    }
                    if ( maxoff >= 2 ) { // a genuine middle position leaves BOTH edges out of the window
                        tp.setMsaColumnOffset( 1 );
                        if ( tp.msaStartBoundaryVisibleForTest() || tp.msaEndBoundaryVisibleForTest() ) {
                            fail( ok, "a middle-scrolled window must show NEITHER boundary (both edges are cutoffs)" );
                        }
                    }
                }
                tp.getOptions().setMsaColumnWidth( 10 );
                tp.setMsaColumnOffset( 0 );
            } );

            // (6) the conservation/consensus track under the alignment
            SwingUtilities.invokeAndWait( () -> {
                tp.setPhylogenyGraphicsType( Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
                tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_LEFT );
                tp.setShowMsa( true );
                tp.getOptions().setMsaColumnWidth( 12 ); // wide enough that the consensus letters are drawn
                tp.setSize( 900, 460 );
                mf[ 0 ].showWhole();
                // it takes vertical space from the tree only when it is actually drawn
                tp.getOptions().setShowMsaConservation( false );
                if ( tp.msaConservationReserveForTest() != 0 ) {
                    fail( ok, "the conservation band must reserve nothing when it is off" );
                }
                final BufferedImage off = AptxUtil
                        .renderPhylogenyToImage( 900, 460, tp, tp.getOptions(), false, 1, false );
                tp.getOptions().setShowMsaConservation( true );
                if ( tp.msaConservationReserveForTest() <= 0 ) {
                    fail( ok, "the conservation band must reserve a band when it is on" );
                }
                mf[ 0 ].showWhole();
                final BufferedImage on = AptxUtil
                        .renderPhylogenyToImage( 900, 460, tp, tp.getOptions(), false, 1, false );
                if ( !imagesDiffer( off, on ) ) {
                    fail( ok, "the conservation track must render something" );
                }
                // the two measures are genuinely different renders on this fixture (column 3 is L,I,M,L: identity
                // 2/4 = 0.50, information 1 - H/ln20 = 0.65), not one drawing dressed up as two
                tp.getOptions().setMsaConservationMeasure( MsaConservation.Measure.IDENTITY );
                final double ident = tp.msaConservationScoreForTest( 3 );
                final BufferedImage as_identity = AptxUtil
                        .renderPhylogenyToImage( 900, 460, tp, tp.getOptions(), false, 1, false );
                tp.getOptions().setMsaConservationMeasure( MsaConservation.Measure.INFORMATION );
                final double info = tp.msaConservationScoreForTest( 3 );
                final BufferedImage as_information = AptxUtil
                        .renderPhylogenyToImage( 900, 460, tp, tp.getOptions(), false, 1, false );
                if ( Math.abs( ident - 0.5 ) > 1e-9 ) {
                    fail( ok, "column 4 identity should be 0.50, got " + ident );
                }
                if ( info <= ident ) {
                    fail( ok, "information should exceed identity on a 2/1/1 column, got " + info );
                }
                if ( !imagesDiffer( as_identity, as_information ) ) {
                    fail( ok, "switching the measure must change the track" );
                }
                tp.getOptions().setMsaConservationMeasure( MsaConservation.Measure.IDENTITY );
                // the consensus is the most common NON-gap residue, so a gappy column still names one: column 2 is
                // Q,Q,Q and one gap -> consensus Q, identity 3/4
                if ( tp.msaConsensusForTest( 2 ) != 'Q' ) {
                    fail( ok, "column 3 consensus should be Q, got " + tp.msaConsensusForTest( 2 ) );
                }
                if ( Math.abs( tp.msaConservationScoreForTest( 2 ) - 0.75 ) > 1e-9 ) {
                    fail( ok, "a gap must count against the column: expected 0.75, got "
                            + tp.msaConservationScoreForTest( 2 ) );
                }
                // ...and the all-gap column names nothing
                if ( tp.msaConsensusForTest( 10 ) != 0 ) {
                    fail( ok, "the all-gap column must have no consensus residue" );
                }
                // the band NAMES its measure, and how many sequences it covers -- an exported conservation chart
                // is unreadable without both
                if ( !"Consensus identity (n = 4)".equals( tp.msaConservationLabelForTest() ) ) {
                    fail( ok, "the track must name its measure and n, got " + tp.msaConservationLabelForTest() );
                }
                tp.getOptions().setMsaConservationMeasure( MsaConservation.Measure.INFORMATION );
                if ( !tp.msaConservationLabelForTest().startsWith( "Information content" ) ) {
                    fail( ok, "the label must follow the chosen measure, got " + tp.msaConservationLabelForTest() );
                }
                tp.getOptions().setMsaConservationMeasure( MsaConservation.Measure.IDENTITY );
                // ...and the name has its OWN reserved row inside the band. Without it the label would be drawn
                // above the bars but outside the reservation -- i.e. over the last alignment row.
                final int[] parts = tp.msaConservationBandPartsForTest();
                if ( parts[ 0 ] <= 0 ) {
                    fail( ok, "the measure name must have its own reserved row in the band" );
                }
                int sum = 0;
                for( final int part : parts ) {
                    sum += part;
                }
                if ( sum != tp.msaConservationReserveForTest() ) {
                    fail( ok, "the band's parts must account for its whole reserved height: " + sum + " vs "
                            + tp.msaConservationReserveForTest() );
                }
            } );
            // (6d) THE TIP LABELS MUST NEVER REACH INTO THE ALIGNMENT. The reservation the alignment is positioned
            // from is measured once per layout, in ROMAN; "Bold Found Labels" then draws a search hit BOLD, a few
            // percent wider, and a search deliberately does not re-measure (it runs per keystroke). So the widest
            // tip becoming a hit used to push its label straight into the first alignment column -- reported by a
            // user, and previously invisible because before the alignment existed it only clipped the right margin.
            SwingUtilities.invokeAndWait( () -> {
                tp.setPhylogenyGraphicsType( Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
                tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_LEFT );
                tp.setShowMsa( true );
                tp.getOptions().setMsaColumnWidth( 12 );
                // names long enough that the label column is a real share of the width
                for( final PhylogenyNode t : tp.getPhylogeny().getExternalNodes() ) {
                    if ( !t.getName().startsWith( "influenza_" ) ) {
                        t.setName( "influenza_" + t.getName() + "_A_H3N2_2026" );
                    }
                }
                tp.getOptions().setBoldFoundLabels( true );
                tp.setSize( 900, 460 );
                mf[ 0 ].showWhole();
                AptxUtil.renderPhylogenyToImage( 900, 460, tp, tp.getOptions(), false, 1, false );
                final float baseline_over = tp.labelOverrunPastTrackForTest();
                if ( baseline_over == Float.NEGATIVE_INFINITY ) {
                    fail( ok, "precondition: no tip label was measured at all -- this block would pass vacuously" );
                    return;
                }
                if ( baseline_over > 0 ) {
                    fail( ok, "with nothing found, the labels already reach into the alignment by "
                            + baseline_over + "px" );
                }
                // now make the WIDEST tip a search hit -- the case the reservation has to survive
                String widest = "";
                for( final PhylogenyNode t : tp.getPhylogeny().getExternalNodes() ) {
                    if ( t.getName().length() > widest.length() ) {
                        widest = t.getName();
                    }
                }
                tp.getControlPanel().getSearchTextField0().setText( widest );
                tp.getControlPanel().search0();
                // deliberately NO re-fit here: a search does not re-measure, which is the whole point
                AptxUtil.renderPhylogenyToImage( 900, 460, tp, tp.getOptions(), false, 1, false );
                final float over = tp.labelOverrunPastTrackForTest();
                if ( over > 0 ) {
                    fail( ok, "a BOLD found label must not reach into the alignment -- it overruns by "
                            + Math.round( over ) + "px (the reservation is measured roman and a search does not "
                            + "re-measure, so it must reserve the bold width up front)" );
                }
                tp.getControlPanel().getSearchTextField0().setText( "" );
                tp.getControlPanel().search0();
                tp.getOptions().setBoldFoundLabels( false );

                // ...and the other half: switching the option ON from Settings AFTER the layout must re-measure.
                // Reserving the bold width is only an upper bound if a layout pass ran while the option was on;
                // the toggle used to just repaint, leaving a roman reservation behind a bold label.
                mf[ 0 ].showWhole();
                AptxUtil.renderPhylogenyToImage( 900, 460, tp, tp.getOptions(), false, 1, false );
                mf[ 0 ]._bold_found_labels_cbmi.setSelected( true );
                mf[ 0 ].actionPerformed( new java.awt.event.ActionEvent( mf[ 0 ]._bold_found_labels_cbmi, 0, "t" ) );
                tp.getControlPanel().getSearchTextField0().setText( widest );
                tp.getControlPanel().search0();
                AptxUtil.renderPhylogenyToImage( 900, 460, tp, tp.getOptions(), false, 1, false );
                final float after_toggle = tp.labelOverrunPastTrackForTest();
                if ( after_toggle > 0 ) {
                    fail( ok, "turning Bold Found Labels on must re-measure the label reservation -- a bold hit "
                            + "overruns the alignment by " + Math.round( after_toggle ) + "px" );
                }
                // The ALIGNED DOMAIN COLUMN hangs off a SECOND reservation (_length_of_longest_text), not the one
                // above -- measuring only that one roman would leave the same defect one track over, on any tree
                // with domain architectures. Both must follow the option.
                final int reserved_bold = tp.lengthOfLongestTextForTest();
                mf[ 0 ]._bold_found_labels_cbmi.setSelected( false );
                mf[ 0 ].actionPerformed( new java.awt.event.ActionEvent( mf[ 0 ]._bold_found_labels_cbmi, 0, "t" ) );
                final int reserved_roman = tp.lengthOfLongestTextForTest();
                if ( reserved_bold <= reserved_roman ) {
                    fail( ok, "the aligned domain column's reservation must widen for bold too (bold "
                            + reserved_bold + " vs roman " + reserved_roman + ")" );
                }
                mf[ 0 ]._bold_found_labels_cbmi.setSelected( false );
                mf[ 0 ].actionPerformed( new java.awt.event.ActionEvent( mf[ 0 ]._bold_found_labels_cbmi, 0, "t" ) );
                tp.getControlPanel().getSearchTextField0().setText( "" );
                tp.getControlPanel().search0();
                // restore the original tip names: (6c) below sweeps panel heights to land on the fractional
                // y-distance that exposes the row seam, and longer labels change the font auto-shrink and so the
                // y-distance -- leaving them renamed would quietly stop that sweep probing the case it guards.
                for( final PhylogenyNode t : tp.getPhylogeny().getExternalNodes() ) {
                    if ( t.getName().startsWith( "influenza_" ) ) {
                        t.setName( t.getName().substring( "influenza_".length() )
                                .replace( "_A_H3N2_2026", "" ) );
                    }
                }
                mf[ 0 ].showWhole();
            } );
            // (6e) A CLICK on a Display checkbox must re-measure with the state the user just chose, not the one
            // they left. The checkboxes are shared by the window and the paint reads the TAB's copy, so a click
            // arrives with the widget flipped and the tab still holding the old value; measuring before copying it
            // across reserved the label width for the PREVIOUS state. User-visible symptom, exactly as reported:
            // turning "Node Name" ON reserved for names OFF and the labels ran into the alignment, turning it OFF
            // reserved for names ON and left a large gap. Drives the REAL listener -- setCheckbox writes the tab
            // through itself and so takes a different path, which is why a sweep built on it saw nothing.
            SwingUtilities.invokeAndWait( () -> {
                tp.setPhylogenyGraphicsType( Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
                tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_LEFT );
                tp.setShowMsa( true );
                tp.getOptions().setMsaColumnWidth( 12 );
                for( final PhylogenyNode t : tp.getPhylogeny().getExternalNodes() ) {
                    if ( !t.getName().startsWith( "influenza_" ) ) {
                        t.setName( "influenza_" + t.getName() + "_A_H3N2_2026" );
                    }
                }
                tp.setSize( 900, 460 );
                mf[ 0 ].showWhole();
                final ControlPanel cp2 = tp.getControlPanel();
                for( final DisplayOption d : DisplayOption.values() ) {
                    final javax.swing.JCheckBox cb = cp2.checkboxForTest( d );
                    if ( cb == null ) {
                        continue; // DISPLAY_AS_PHYLOGRAM is a radio group, not a checkbox
                    }
                    final boolean was = cb.isSelected();
                    for( final boolean on : new boolean[] { !was, was } ) {
                        cb.setSelected( on );
                        cp2.actionPerformed( new java.awt.event.ActionEvent( cb, 0, "click" ) );
                        AptxUtil.renderPhylogenyToImage( 900, 460, tp, tp.getOptions(), false, 1, false );
                        final float over = tp.labelOverrunPastTrackForTest();
                        if ( over == Float.NEGATIVE_INFINITY ) {
                            continue; // that click hid the external data: nothing to measure, nothing to prove
                        }
                        if ( over > 0 ) {
                            fail( ok, "clicking " + d + " " + ( on ? "on" : "off" )
                                    + " left the labels reaching " + Math.round( over )
                                    + "px into the alignment -- the reservation was measured before the click was "
                                    + "copied onto the tab" );
                            return;
                        }
                    }
                }
                for( final PhylogenyNode t : tp.getPhylogeny().getExternalNodes() ) {
                    if ( t.getName().startsWith( "influenza_" ) ) {
                        t.setName( t.getName().substring( "influenza_".length() ).replace( "_A_H3N2_2026", "" ) );
                    }
                }
                mf[ 0 ].showWhole();
            } );
            // (6c) tip-aligned cells TILE: adjacent row bands must abut exactly, at every layout. The boundary
            // between two rows used to be derived twice -- (y + ydistance) for one, (y - ydistance) for the next --
            // and float noise could round those a pixel apart, leaving a white seam across the alignment.
            SwingUtilities.invokeAndWait( () -> {
                tp.setPhylogenyGraphicsType( Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
                tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_LEFT );
                tp.setShowMsa( true );
                // (these few tips' rows are exact fractions of a pixel, so no height here meets the float noise itself:
                // CollapsedMarksAndColorsTest.noSeam does, on ten tips)
                for( int h = 331; h <= 520; h += 7 ) {
                    tp.setSize( 700, h );
                    mf[ 0 ].showWhole();
                    tp.calcParametersForPainting( 700, h );
                    // the rows as DRAWN: the paint places the tips (until then they stand where the last height put them)
                    final Graphics2D pg = new BufferedImage( 700, h, BufferedImage.TYPE_INT_RGB ).createGraphics();
                    tp.paintComponent( pg );
                    pg.dispose();
                    final int[][] bands = tp.tipRowBandsForTest();
                    for( int i = 0; i < ( bands.length - 1 ); ++i ) {
                        final int bottom = bands[ i ][ 0 ] + bands[ i ][ 1 ];
                        if ( bottom != bands[ i + 1 ][ 0 ] ) {
                            fail( ok, "alignment rows must tile with no seam or overlap: at height " + h + " row "
                                    + i + " ends at " + bottom + " but row " + ( i + 1 ) + " starts at "
                                    + bands[ i + 1 ][ 0 ] );
                            return;
                        }
                    }
                }
            } );
            // (6b) scored over the tips ON SCREEN: collapsing a clade re-scores the profile for what is left
            SwingUtilities.invokeAndWait( () -> mf[ 0 ].dispose() );
            checkFollowsVisibleTips( ok );
            checkGapRunIsOneLine( ok );
            return ok[ 0 ];
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
    }

    private static void checkLayout( final MainFrame mf, final TreePanel tp, final boolean[] ok, final String name,
                                     final Options.PHYLOGENY_GRAPHICS_TYPE type, final Options.TREE_ORIENTATION orient,
                                     final int w, final int h, final boolean expect_msa ) throws Exception {
        final int[] off = { 0 }, on = { 0 };
        SwingUtilities.invokeAndWait( () -> {
            tp.setPhylogenyGraphicsType( type );
            tp.setTreeOrientation( orient );
            tp.setPreferredSize( new java.awt.Dimension( w, h ) );
            tp.setSize( w, h );
            mf.showWhole();
            tp.calcParametersForPainting( w, h );
            tp.setShowMsa( false );
            off[ 0 ] = countSaturated( AptxUtil.renderPhylogenyToImage( w, h, tp, tp.getOptions(), false, 1, false ) );
            tp.setShowMsa( true );
            on[ 0 ] = countSaturated( AptxUtil.renderPhylogenyToImage( w, h, tp, tp.getOptions(), false, 1, false ) );
        } );
        if ( expect_msa ) {
            if ( on[ 0 ] <= ( off[ 0 ] + 300 ) ) {
                fail( ok, "the alignment must add colored cells in " + name + " (" + off[ 0 ] + " -> " + on[ 0 ] + ")" );
            }
        }
        else if ( on[ 0 ] > ( off[ 0 ] + 300 ) ) {
            fail( ok, "the alignment must NOT draw in " + name + " (" + off[ 0 ] + " -> " + on[ 0 ] + ")" );
        }
    }

    /** Whether two same-size renders differ in a non-trivial number of pixels (the alignment window shows other columns). */
    private static boolean imagesDiffer( final BufferedImage a, final BufferedImage b ) {
        if ( ( a.getWidth() != b.getWidth() ) || ( a.getHeight() != b.getHeight() ) ) {
            return true;
        }
        int diff = 0;
        for( int x = 0; x < a.getWidth(); ++x ) {
            for( int y = 0; y < a.getHeight(); ++y ) {
                if ( a.getRGB( x, y ) != b.getRGB( x, y ) ) {
                    if ( ++diff > 200 ) {
                        return true;
                    }
                }
            }
        }
        return false;
    }

    /** Light-gray, near-neutral pixels -- the faint gap lines land here; the tree's antialiasing is identical on vs
     *  off so it cancels in the delta, isolating the gap lines. */
    private static int countFaintGray( final BufferedImage img ) {
        int n = 0;
        for( int x = 0; x < img.getWidth(); ++x ) {
            for( int y = 0; y < img.getHeight(); ++y ) {
                if ( isFaintGray( img.getRGB( x, y ) ) ) {
                    ++n;
                }
            }
        }
        return n;
    }

    private static boolean isFaintGray( final int rgb ) {
        final int r = ( rgb >> 16 ) & 0xFF, gc = ( rgb >> 8 ) & 0xFF, b = rgb & 0xFF;
        return ( ( Math.max( r, Math.max( gc, b ) ) - Math.min( r, Math.min( gc, b ) ) ) <= 12 ) && ( r >= 180 )
                && ( r <= 245 );
    }

    /** Colored (non-grayscale) pixels -- the tree is grayscale, so this isolates the colored alignment cells. */
    private static int countSaturated( final BufferedImage img ) {
        int n = 0;
        for( int x = 0; x < img.getWidth(); ++x ) {
            for( int y = 0; y < img.getHeight(); ++y ) {
                final int rgb = img.getRGB( x, y );
                final int r = ( rgb >> 16 ) & 0xFF, gc = ( rgb >> 8 ) & 0xFF, b = rgb & 0xFF;
                if ( ( Math.max( r, Math.max( gc, b ) ) - Math.min( r, Math.min( gc, b ) ) ) > 40 ) {
                    ++n;
                }
            }
        }
        return n;
    }

    /**
     * A run of consecutive gaps is ONE faint line: exactly one logical pixel thick, one ink value along its whole
     * length, and centred in its row. Rendered at 2x (a Retina screen) through the real paint. A line per cell overlapped the translucent ink
     * at every cell border (a darker dot, read as a short vertical tick), and an antialiased stroke on an integer y
     * smeared over three device rows (read as several lines when magnified) -- each half is asserted separately.
     */
    private static void checkGapRunIsOneLine( final boolean[] ok ) {
        try {
            final PhylogenyNode root = new PhylogenyNode();
            root.addAsChild( alignedTip( "g1", "MKQLEDPFGH" ) );
            root.addAsChild( alignedTip( "g2", "M--------H" ) ); // an 8-gap run between two residues
            root.addAsChild( alignedTip( "g3", "MKQLEDPFGH" ) );
            final Phylogeny phy = new Phylogeny();
            phy.setRoot( root );
            phy.setRooted( true );
            phy.externalNodesHaveChanged();
            final MainFrame[] mf = new MainFrame[ 1 ];
            SwingUtilities.invokeAndWait( () -> mf[ 0 ] = MainFrameApplication
                    .createInstance( new Phylogeny[] { phy }, new Configuration(), "gaps" ) );
            // a tree opens WITHOUT its alignment (Christian, 2026-12-04): shown here as a user shows it, by the checkbox
            SwingUtilities.invokeAndWait( () -> mf[ 0 ].getMainPanel().getControlPanel().setCheckbox( DisplayOption.SHOW_MSA, true ) );
            final int scale = 2;
            final int cw = 20;
            final BufferedImage[] img = new BufferedImage[ 1 ];
            final int[][] band = new int[ 1 ][];
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                tp.getOptions().setGraphicsExportWhiteBackground( true );
                tp.getOptions().setShowOverview( false );
                tp.setOvOn( false );
                tp.getOptions().setMsaColumnWidth( cw );
                tp.setShowMsa( true );
                tp.setSize( 760, 300 );
                mf[ 0 ].showWhole();
                tp.calcParametersForPainting( 760, 300 );
                img[ 0 ] = AptxUtil.renderPhylogenyToImage( 760, 300, tp, tp.getOptions(), false, scale, false );
                band[ 0 ] = tp.tipRowBandsForTest()[ 1 ]; // after the render: it lays the panel out for the image
            } );
            // device rows of g2's band carrying a long faint-gray run: the gap line and nothing else is that long
            final int min_run = ( 8 * cw * scale * 3 ) / 4;
            int line_rows = 0;
            int first_line_row = -1;
            java.util.Set<Integer> inks = new java.util.TreeSet<>();
            for( int y = band[ 0 ][ 0 ] * scale; y < Math.min( img[ 0 ].getHeight(),
                                                                ( band[ 0 ][ 0 ] + band[ 0 ][ 1 ] ) * scale ); ++y ) {
                int best_start = -1, best_len = 0, start = -1;
                for( int x = 0; x <= img[ 0 ].getWidth(); ++x ) {
                    final boolean gray = ( x < img[ 0 ].getWidth() ) && isFaintGray( img[ 0 ].getRGB( x, y ) );
                    if ( gray && ( start < 0 ) ) {
                        start = x;
                    }
                    else if ( !gray && ( start >= 0 ) ) {
                        if ( ( x - start ) > best_len ) {
                            best_len = x - start;
                            best_start = start;
                        }
                        start = -1;
                    }
                }
                if ( best_len >= min_run ) {
                    if ( first_line_row < 0 ) {
                        first_line_row = y;
                    }
                    ++line_rows;
                    for( int x = best_start; x < ( best_start + best_len ); ++x ) {
                        inks.add( img[ 0 ].getRGB( x, y ) & 0xFFFFFF );
                    }
                }
            }
            if ( line_rows == 0 ) {
                fail( ok, "the 8-gap run drew no faint line (fixture or band lookup broken)" );
            }
            else {
                if ( line_rows != scale ) {
                    fail( ok, "a gap line must be exactly 1 logical px thick (" + scale + " device rows at " + scale
                            + "x), got " + line_rows + " rows" );
                }
                // CENTRED in its row. Only an EVEN-height row can tell a centred line from one snapped to the logical
                // grid (which sits half a logical px low there), so the fixture must provide one.
                if ( ( band[ 0 ][ 1 ] % 2 ) != 0 ) {
                    fail( ok, "fixture: g2's row must be an even number of logical px tall to test centring, got "
                            + band[ 0 ][ 1 ] );
                }
                final double band_centre = ( band[ 0 ][ 0 ] + ( band[ 0 ][ 1 ] / 2.0 ) ) * scale;
                final double line_centre = first_line_row + ( line_rows / 2.0 );
                if ( Math.abs( line_centre - band_centre ) > 0.5 ) {
                    fail( ok, "a gap line must be vertically centred in its row: centre " + line_centre
                            + " vs row centre " + band_centre + " (device px)" );
                }
                if ( inks.size() != 1 ) {
                    fail( ok, "a run of gaps must be ONE even line, no darker dots at cell borders; inks "
                            + inks.size() + ": " + inks );
                }
            }
            // A VECTOR export has no device pixels to snap to: EPS draws pre-scaled px->mm (0.353), where snapping to
            // "one device unit" drew the line 2.8x too thick and up to 1.4 px off centre. The run is the one rect as
            // wide as 8 columns; it must be exactly 1 px tall and centred on its row.
            final String[] eps = { null };
            final int[][] eps_band = new int[ 1 ][];
            SwingUtilities.invokeAndWait( () -> {
                try {
                    final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                    final File dir = java.nio.file.Files.createTempDirectory( "aptx-gap" ).toFile();
                    dir.deleteOnExit();
                    final File f = new File( dir, "gap.eps" );
                    f.deleteOnExit();
                    VectorGraphicsExporter.writePhylogenyToVectorGraphicsFile( f.getAbsolutePath(), tp, 760, 300,
                            VectorGraphicsExporter.Format.EPS, true, true );
                    eps[ 0 ] = new String( java.nio.file.Files.readAllBytes( f.toPath() ), "UTF-8" );
                    eps_band[ 0 ] = tp.tipRowBandsForTest()[ 1 ];
                }
                catch ( final Exception e ) {
                    e.printStackTrace();
                }
            } );
            if ( eps[ 0 ] == null ) {
                fail( ok, "EPS export of the gap fixture failed" );
            }
            else {
                final java.util.regex.Matcher m = java.util.regex.Pattern
                        .compile( "newpath (\\S+) (\\S+) (\\S+) (\\S+) rect Z fill" ).matcher( eps[ 0 ] );
                int runs = 0;
                while ( m.find() ) {
                    if ( Math.abs( Double.parseDouble( m.group( 3 ) ) - ( 8 * cw ) ) > 1e-6 ) {
                        continue;
                    }
                    ++runs;
                    final double y = Double.parseDouble( m.group( 2 ) );
                    final double h = Double.parseDouble( m.group( 4 ) );
                    final double row_centre = eps_band[ 0 ][ 0 ] + ( eps_band[ 0 ][ 1 ] / 2.0 );
                    if ( ( Math.abs( h - 1 ) > 1e-6 ) || ( Math.abs( ( y + ( h / 2 ) ) - row_centre ) > 1e-6 ) ) {
                        fail( ok, "EPS: a gap line must be 1 px tall and centred on its row (centre " + row_centre
                                + "), got y=" + y + " h=" + h );
                    }
                }
                if ( runs != 1 ) {
                    fail( ok, "EPS: expected exactly one gap rect " + ( 8 * cw ) + " wide, found " + runs );
                }
            }
            SwingUtilities.invokeAndWait( () -> mf[ 0 ].dispose() );
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            ok[ 0 ] = false;
        }
    }

    /**
     * The profile describes what is on screen. Two clades whose first column differs (A,A vs C,C): with everything
     * visible the column is a 2/2 split, and collapsing one clade must leave the other perfectly conserved. Without
     * the recompute the track would keep describing sequences the user can no longer see.
     */
    private static void checkFollowsVisibleTips( final boolean[] ok ) {
        try {
            final PhylogenyNode root = new PhylogenyNode();
            final PhylogenyNode clade_a = new PhylogenyNode();
            clade_a.setName( "cladeA" );
            clade_a.addAsChild( alignedTip( "a1", "AKQL" ) );
            clade_a.addAsChild( alignedTip( "a2", "AKQL" ) );
            final PhylogenyNode clade_c = new PhylogenyNode();
            clade_c.setName( "cladeC" );
            clade_c.addAsChild( alignedTip( "c1", "CKQL" ) );
            clade_c.addAsChild( alignedTip( "c2", "CKQL" ) );
            root.addAsChild( clade_a );
            root.addAsChild( clade_c );
            final Phylogeny phy = new Phylogeny();
            phy.setRoot( root );
            phy.setRooted( true );
            phy.externalNodesHaveChanged();
            final MainFrame[] mf = new MainFrame[ 1 ];
            SwingUtilities.invokeAndWait( () -> mf[ 0 ] = MainFrameApplication
                    .createInstance( new Phylogeny[] { phy }, new Configuration(), "msacons" ) );
            // a tree opens WITHOUT its alignment (Christian, 2026-12-04): shown here as a user shows it, by the checkbox
            SwingUtilities.invokeAndWait( () -> mf[ 0 ].getMainPanel().getControlPanel().setCheckbox( DisplayOption.SHOW_MSA, true ) );
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                // Pin the layout: collapse() pops a MODAL dialog in UNROOTED, and a modal opened inside
                // invokeAndWait never returns -- the persisted display type is inherited on a standalone run.
                tp.setPhylogenyGraphicsType( Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
                tp.setShowMsa( true );
                tp.getOptions().setShowMsaConservation( true );
                tp.getOptions().setMsaConservationMeasure( MsaConservation.Measure.IDENTITY );
                tp.setSize( 700, 460 );
                mf[ 0 ].showWhole();
                if ( Math.abs( tp.msaConservationScoreForTest( 0 ) - 0.5 ) > 1e-9 ) {
                    fail( ok, "with all four tips visible column 1 is a 2/2 split (0.50), got "
                            + tp.msaConservationScoreForTest( 0 ) );
                }
                PhylogenyNode target = null;
                for( final PhylogenyNode n : tp.getPhylogeny().getNodes( "cladeC" ) ) {
                    target = n;
                }
                tp.collapse( target );
                mf[ 0 ].getMainPanel().getControlPanel().displayedPhylogenyMightHaveChanged( true );
                // a collapse never changes a number (Christian, 2026-12-16): still all four sequences, and the
                // caption says that two of them are not among the rows on screen
                if ( Math.abs( tp.msaConservationScoreForTest( 0 ) - 0.5 ) > 1e-9 ) {
                    fail( ok, "with the C clade collapsed column 1 is still the 2/2 split (0.50) -- got "
                            + tp.msaConservationScoreForTest( 0 ) );
                }
                if ( !"Consensus identity (n = 4, 2 in collapsed clades)".equals( tp.msaConservationCaption() ) ) {
                    fail( ok, "...and the caption names the two hidden sequences, got " + tp.msaConservationCaption() );
                }
                // a narrower band gives up the collapsed clades' share first, then the count, then the caption
                final java.awt.FontMetrics fm = tp.getFontMetrics( tp.getFont() );
                final String[] forms = { "Consensus identity (n = 4, 2 in collapsed clades)", "Consensus identity (n = 4)",
                        "Consensus identity", null };
                for( int i = 0; i < 3; ++i ) {
                    final int room = fm.stringWidth( forms[ i ] );
                    if ( !forms[ i ].equals( tp.msaConservationCaption( fm, room ) )
                            || !java.util.Objects.equals( forms[ i + 1 ], tp.msaConservationCaption( fm, room - 1 ) ) ) {
                        fail( ok, "the caption in " + room + " px is \"" + forms[ i ] + "\" and in a pixel less \""
                                + forms[ i + 1 ] + "\", got " + tp.msaConservationCaption( fm, room ) + " and "
                                + tp.msaConservationCaption( fm, room - 1 ) );
                    }
                }
                // a SUBTREE is another question: scored over its own two sequences
                tp.collapse( target );
                tp.subTree( target );
                if ( ( Math.abs( tp.msaConservationScoreForTest( 0 ) - 1.0 ) > 1e-9 ) || ( tp.msaConsensusForTest( 0 ) != 'C' )
                        || !"Consensus identity (n = 2)".equals( tp.msaConservationCaption() ) ) {
                    fail( ok, "in the subtree view of the C clade column 1 is all C, got "
                            + tp.msaConservationScoreForTest( 0 ) + " " + tp.msaConservationCaption() );
                }
            } );
            SwingUtilities.invokeAndWait( () -> mf[ 0 ].dispose() );
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            ok[ 0 ] = false;
        }
    }

    private static Phylogeny alignedTree() {
        final PhylogenyNode root = new PhylogenyNode();
        for( int i = 0; i < ALIGN.length; ++i ) {
            root.addAsChild( alignedTip( "seq_" + ( i + 1 ), ALIGN[ i ] ) );
        }
        final Phylogeny phy = new Phylogeny();
        phy.setRoot( root );
        phy.setRooted( true );
        phy.externalNodesHaveChanged();
        return phy;
    }

    private static PhylogenyNode alignedTip( final String name, final String seq ) {
        final PhylogenyNode n = new PhylogenyNode();
        n.setName( name );
        final Sequence s = new Sequence();
        s.setMolecularSequence( seq );
        s.setMolecularSequenceAligned( true );
        n.getNodeData().addSequence( s );
        return n;
    }

    private static void fail( final boolean[] ok, final String message ) {
        System.out.println( "  [MsaTrackRenderTest] " + message );
        ok[ 0 ] = false;
    }

    private MsaTrackRenderTest() {
        // not instantiable
    }
}
