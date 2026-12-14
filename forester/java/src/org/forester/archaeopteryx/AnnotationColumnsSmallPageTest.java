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

import java.awt.Font;
import java.awt.GraphicsEnvironment;
import java.awt.font.FontRenderContext;
import java.awt.geom.Rectangle2D;
import java.io.File;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.EnumSet;
import java.util.List;

import javax.swing.SwingUtilities;

import org.forester.archaeopteryx.tools.NodeDataImporter;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;

/**
 * Annotation columns on a SMALL PAGE ({@code TreePanel.fitAnnotationColumnsToGrant}): in a fixed-size export where
 * the columns at their own widths would leave the tree less than its share, the colour-strip, heat-map, matrix and
 * symbol columns are drawn narrower -- one factor for all, just enough for the tree's share, never below the width
 * that keeps their headers apart at 6 pt -- and the headers smaller to fit them. Before, the 18-column clustergram
 * (226 pt of columns) left the tree NOTHING on an 85 mm page, every tip in one column of dots, the matrix running off
 * the page; 35 pt of 300 at 120 x 100 mm.
 * <ul>
 * <li>the clustergram (sparse-accessory-genome + its table, View &gt; Clustergram), root-left: at 180 x 130 mm, with
 * the tree share at 50% and no legend column, the tree gets its share and the columns give up no more than that takes;
 * at 120 x 100 mm and 85 x 85 mm the columns at their floor, the tree drawn, the matrix on the page, the headers
 * apart, and at 85 mm its legend still in the strip; at widths from 140 to 230 mm the tracks take no more than the
 * budget granted; root-top at 120 x 100 mm too; the circular layout by its own rule (CircularExportFitTest); not on
 * screen; nothing left behind after
 * the export;</li>
 * <li>the 40-column pangenome from 200 to 360 mm, across the width where its legend column is kept: the tracks take
 * no more than the budget granted;</li>
 * <li>a strip, a symbol, a bar and a text column at 85 x 130 mm (tall enough that the rows hold 12 pt labels, which a
 * square page would draw smaller, {@code fitLabelsToRows}): the strip and the symbol narrowed, the bar and the text at
 * their own widths; the headers drawn smaller (12 pt labels: a 10 pt small font) -- measured in the render, root-left
 * and root-top -- and the band above the tree with them;</li>
 * <li>heat-map and matrix columns at 76 x 130 mm (as tall, for the same reason) narrowed alike; at 180 x 130 mm, where
 * the tree already has its share,
 * untouched;</li>
 * <li>which column types narrow, every type named.</li>
 * </ul>
 */
public final class AnnotationColumnsSmallPageTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "AnnotationColumnsSmallPage: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        final boolean[] ok = { true };
        typesOk( ok );
        if ( GraphicsEnvironment.isHeadless() ) {
            return ok[ 0 ];
        }
        try {
            clustergram( ok );
            pangenome( ok );
            mixedColumns( ok );
            heatMaps( ok );
        }
        catch ( final Throwable t ) {
            fail( ok, "unexpected: " + t );
            t.printStackTrace();
        }
        return ok[ 0 ];
    }

    /** Every column type, named: the four whose width carries nothing narrow, the rest keep their widths. */
    private static void typesOk( final boolean[] ok ) {
        final EnumSet<AnnotationColumns.Type> narrow = EnumSet.of( AnnotationColumns.Type.COLOR_STRIP,
                                                                    AnnotationColumns.Type.HEATMAP,
                                                                    AnnotationColumns.Type.MATRIX,
                                                                    AnnotationColumns.Type.SYMBOL );
        for( final AnnotationColumns.Type t : AnnotationColumns.Type.values() ) {
            if ( TreePanel.annotationColumnTypeNarrowable( t ) != narrow.contains( t ) ) {
                fail( ok, "a " + t + " column " + ( narrow.contains( t ) ? "narrows" : "keeps its width" )
                        + " on a small page" );
            }
        }
    }

    // ---- the clustergram ------------------------------------------------------------------------------------------

    private static void clustergram( final boolean[] ok ) throws Exception {
        final Phylogeny phy = FigureRenderer.readTrees( new File( "forester/demo/sparse-accessory-genome.xml" ) )[ 0 ];
        final NodeDataImporter.Table table = NodeDataImporter.parseTable( Files
                .readString( new File( "forester/demo/sparse-accessory-genome.tsv" ).toPath() ) );
        NodeDataImporter.apply( phy, table, table.defaultKeyColumn(), NodeDataImporter.MatchBy.TIP_NAME );
        // (guarded: View > Clustergram on a tree without fields opens a message box)
        int with_data = 0;
        for( final PhylogenyNode t : phy.getExternalNodes() ) {
            if ( ( t.getNodeData().getProperties() != null ) && ( t.getNodeData().getProperties().size() > 0 ) ) {
                ++with_data;
            }
        }
        if ( with_data != phy.getNumberOfExternalNodes() ) {
            fail( ok, "fixture: the table reaches every tip of the clustergram demo, got " + with_data + " of "
                    + phy.getNumberOfExternalNodes() );
            return;
        }
        withWindow( phy, ok, ( mf, tp ) -> {
            mf.applyClustergramPreset();
            showRootLeft( mf, tp );
            final int n = tp.annotationColumnCountForTest();
            boolean all_matrix = n == 18;
            for( int i = 0; i < n; ++i ) {
                all_matrix &= tp.annotationColumnsForTest().getColumn( i ).getType() == AnnotationColumns.Type.MATRIX;
            }
            if ( !all_matrix ) {
                fail( ok, "fixture: View > Clustergram on the demo shows 18 matrix columns, got " + n );
                return;
            }
            // 180 x 130 mm with the tree share at 50% (as the slider sets it) and the legend column off, so the tree
            // is under its share by construction: now exactly its share, the columns narrowed by no more than that
            // takes (each a whole point: at most one point a column to spare)
            final javax.swing.JSlider slider = mf.getMainPanel().getControlPanel().treeShareSliderForTest();
            final int share_before = slider.getValue();
            tp.setReserveLegendColumn( false );
            slider.setValue( 50 );
            try {
                if ( Math.abs( tp.getOptions().getTreeWidthShare() - 0.5 ) > 1e-9 ) {
                    fail( ok, "fixture: the tree share at 50%, got " + tp.getOptions().getTreeWidthShare() );
                }
                export( tp, 180, 130, () -> {
                    final int share = share( tp, 180 );
                    final int tree = tp.grantedTreeWidthForTest();
                    final int[] w = widths( tp );
                    if ( !tp.annotationColumnsNarrowedForTest() || !allEqual( w ) || ( w[ 0 ] >= wanted( tp, 0 ) )
                            || ( w[ 0 ] <= tp.annotationColumnFloorForTest() ) ) {
                        fail( ok, "clustergram at 180 x 130 mm: the 18 matrix columns narrowed alike, above their floor "
                                + tp.annotationColumnFloorForTest() + " and below their own " + wanted( tp, 0 ) + ", got "
                                + java.util.Arrays.toString( w ) + " (tree " + tree + " of a share of " + share
                                + ", labels " + tp.labelFontSizeForTest() + " pt)" );
                    }
                    if ( ( tree < share ) || ( tree > ( share + n ) ) ) {
                        fail( ok, "clustergram at 180 x 130 mm: the tree gets its share, " + share
                                + " pt, and the columns give up no more than that (" + n + " pt of rounding), got " + tree );
                    }
                    if ( treeDepth( tp ) < ( 0.8 * share ) ) {
                        fail( ok, "clustergram at 180 x 130 mm: the tree is DRAWN that wide, got a depth of "
                                + treeDepth( tp ) + " for a share of " + share );
                    }
                    onPage( ok, "clustergram at 180 x 130 mm", tp, 180 );
                } );
            }
            finally {
                slider.setValue( share_before );
                tp.setReserveLegendColumn( true );
            }
            // ONE BUDGET: at page widths from 140 to 230 mm, the legend column on, the tracks beside the tree take no
            // more than the budget granted them -- the legend column is judged on the columns at their own widths both
            // before the budget and after it, so a column kept only because the narrowed stack made room (which the
            // budget never granted) cannot appear
            for( int w_mm = 140; w_mm <= 230; w_mm += 10 ) {
                final int page_mm = w_mm;
                export( tp, page_mm, 130, () -> {
                    final int usable = spec( page_mm, 130 ).layoutWidthPt() - 40;
                    final int side = tp.actualSideWidthForTest();
                    if ( side > ( usable - tp.grantedTreeWidthForTest() ) ) {
                        fail( ok, "clustergram at " + page_mm + " x 130 mm: the tracks beside the tree take " + side
                                + " pt, the budget left them " + ( usable - tp.grantedTreeWidthForTest() )
                                + " (legend column " + tp.legendColumnReserve() + ")" );
                    }
                } );
            }
            // 120 x 100 mm (35 pt of tree before) and 85 x 85 mm (none): the columns at their floor
            for( final int[] mm : new int[][] { { 120, 100 }, { 85, 85 } } ) {
                final String at = "clustergram at " + mm[ 0 ] + " x " + mm[ 1 ] + " mm";
                export( tp, mm[ 0 ], mm[ 1 ], () -> {
                    final int[] w = widths( tp );
                    final int floor = tp.annotationColumnFloorForTest();
                    for( final int x : w ) {
                        if ( x != floor ) {
                            fail( ok, at + ": every matrix column at its floor, " + floor + " pt, got "
                                    + java.util.Arrays.toString( w ) );
                            break;
                        }
                    }
                    if ( treeDepth( tp ) < 10 ) {
                        fail( ok, at + ": the tree is drawn (it had no width before), got a depth of " + treeDepth( tp ) );
                    }
                    onPage( ok, at, tp, mm[ 0 ] );
                    headersApart( ok, at, tp );
                    final float small = tp.getMainPanel().getTreeFontSet().getSmallFont().getSize2D();
                    if ( tp.annotationHeaderFontSizeForTest() < Math.min( 6f, small ) ) {
                        fail( ok, at + ": the headers at 6 pt at the least (or the small font, " + small
                                + " pt, below that), got " + tp.annotationHeaderFontSizeForTest() );
                    }
                    if ( ( mm[ 0 ] == 85 ) && ( tp.legendStripHeightForTest() <= 0 ) ) {
                        fail( ok, at + ": its legend still goes to the strip below the tree (the columns are judged at"
                                + " their own widths when the legend column is given up)" );
                    }
                } );
            }
            // ROOT-TOP: the columns are bands below the tips; at 120 x 100 mm the tree had no depth at all
            tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_TOP );
            try {
                export( tp, 120, 100, () -> {
                    if ( !tp.annotationColumnsNarrowedForTest() || ( treeDepth( tp ) < 10 ) ) {
                        fail( ok, "clustergram root-top at 120 x 100 mm: the columns narrowed and the tree drawn, got "
                                + java.util.Arrays.toString( widths( tp ) ) + " and a depth of " + treeDepth( tp ) );
                    }
                } );
            }
            finally {
                tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_LEFT );
            }
            // NOT ON SCREEN: a window too narrow for the columns keeps them at their widths
            tp.calcParametersForPainting( 400, 700 );
            if ( tp.annotationColumnsNarrowedForTest() || ( tp.annotationColumnWidthForTest( 0 ) != wanted( tp, 0 ) ) ) {
                fail( ok, "on screen the columns keep their widths, got " + tp.annotationColumnWidthForTest( 0 )
                        + " of " + wanted( tp, 0 ) );
            }
            // NOTHING LEFT BEHIND: after an export that narrowed them, the window's columns and headers are its own
            showRootLeft( mf, tp );
            export( tp, 85, 85, () -> {
                if ( !tp.annotationColumnsNarrowedForTest() ) {
                    fail( ok, "precondition: at 85 mm the columns are narrowed" );
                }
            } );
            final float small = tp.getMainPanel().getTreeFontSet().getSmallFont().getSize2D();
            if ( tp.annotationColumnsNarrowedForTest() || ( tp.annotationColumnWidthForTest( 0 ) != wanted( tp, 0 ) )
                    || ( tp.annotationHeaderFontSizeForTest() != small ) ) {
                fail( ok, "after the export the window's columns are at their own widths and the headers in the small"
                        + " font, got " + tp.annotationColumnWidthForTest( 0 ) + " of " + wanted( tp, 0 ) + ", "
                        + tp.annotationHeaderFontSizeForTest() + " pt of " + small );
            }
            // THE CIRCULAR LAYOUT narrows its rings by its own rule (outside the labels, out of the radius the tree's
            // share leaves: CircularExportFitTest), not by the width budget
            mf.typeChanged( mf._circular_type_cbmi );
            try {
                export( tp, 85, 85, () -> {
                    if ( !tp.annotationColumnsNarrowedForTest() ) {
                        fail( ok, "circular at 85 mm: the rings narrowed by the circle's own rule" );
                    }
                } );
            }
            finally {
                showRootLeft( mf, tp );
            }
        } );
    }

    // ---- the 40-column pangenome: one budget across the legend column's boundary ------------------------------------

    /**
     * The legend column is judged on the columns at their OWN widths, as before the narrowing: on the narrower pages
     * of the sweep the 40 columns at their own widths leave it no room, so it is given up (its legend goes to the strip)
     * though the narrowed columns would have left it some -- judged on those, it was kept at every width. On the
     * clustergram the two judgements never differ (18 columns never narrow far enough). And at every width the tracks
     * take no more than the budget granted. Swept from 200 to 360 mm, which reaches the width where the column is
     * kept.
     */
    private static void pangenome( final boolean[] ok ) throws Exception {
        final Phylogeny phy = FigureRenderer.readTrees( new File( "forester/demo/pangenome-presence-absence.xml" ) )[ 0 ];
        final NodeDataImporter.Table table = NodeDataImporter.parseTable( Files
                .readString( new File( "forester/demo/pangenome-presence-absence.tsv" ).toPath() ) );
        NodeDataImporter.apply( phy, table, table.defaultKeyColumn(), NodeDataImporter.MatchBy.TIP_NAME );
        int with_data = 0;
        for( final PhylogenyNode t : phy.getExternalNodes() ) {
            if ( ( t.getNodeData().getProperties() != null ) && ( t.getNodeData().getProperties().size() > 0 ) ) {
                ++with_data;
            }
        }
        if ( with_data != phy.getNumberOfExternalNodes() ) {
            fail( ok, "fixture: the table reaches every tip of the pangenome demo, got " + with_data + " of "
                    + phy.getNumberOfExternalNodes() );
            return;
        }
        withWindow( phy, ok, ( mf, tp ) -> {
            mf.applyClustergramPreset();
            showRootLeft( mf, tp );
            if ( tp.annotationColumnCountForTest() != 40 ) {
                fail( ok, "fixture: View > Clustergram on the pangenome shows 40 columns, got "
                        + tp.annotationColumnCountForTest() );
                return;
            }
            final boolean[] given_up_narrowed = { false };
            final boolean[] kept = { false };
            for( int w_mm = 200; w_mm <= 360; w_mm += 20 ) {
                final int page_mm = w_mm;
                export( tp, page_mm, 130, () -> {
                    final int usable = spec( page_mm, 130 ).layoutWidthPt() - 40;
                    final int side = tp.actualSideWidthForTest();
                    if ( side > ( usable - tp.grantedTreeWidthForTest() ) ) {
                        fail( ok, "pangenome at " + page_mm + " x 130 mm: the tracks beside the tree take " + side
                                + " pt, the budget left them " + ( usable - tp.grantedTreeWidthForTest() )
                                + " (legend column " + tp.legendColumnReserve() + ")" );
                    }
                    if ( tp.legendColumnReserve() > 0 ) {
                        kept[ 0 ] = true;
                    }
                    else if ( tp.annotationColumnsNarrowedForTest() ) {
                        given_up_narrowed[ 0 ] = true;
                    }
                } );
            }
            if ( !given_up_narrowed[ 0 ] ) {
                fail( ok, "pangenome from 200 to 360 mm: the legend column is judged on the columns at their own widths"
                        + " -- given up on the narrower pages, beside the narrowed columns -- got it kept at every width" );
            }
            if ( !kept[ 0 ] ) {
                fail( ok, "fixture: by 360 mm the pangenome's legend column is kept" );
            }
        } );
    }

    // ---- a strip, a symbol, a bar and a text column ---------------------------------------------------------------

    private static void mixedColumns( final boolean[] ok ) throws Exception {
        final Phylogeny phy = FigureRenderer.readTrees( new File( "forester/demo/annotation-columns.xml" ) )[ 0 ];
        withWindow( phy, ok, ( mf, tp ) -> {
            showRootLeft( mf, tp );
            final List<AnnotationColumns.ColumnSpec> specs = new ArrayList<>();
            specs.add( new AnnotationColumns.ColumnSpec( "data:host", AnnotationColumns.Type.COLOR_STRIP ) );
            specs.add( new AnnotationColumns.ColumnSpec( "data:segment", AnnotationColumns.Type.SYMBOL ) );
            specs.add( new AnnotationColumns.ColumnSpec( "data:viral_load", AnnotationColumns.Type.BAR ) );
            specs.add( new AnnotationColumns.ColumnSpec( "data:clade", AnnotationColumns.Type.TEXT ) );
            tp.setAnnotationColumns( specs );
            if ( tp.annotationColumnCountForTest() != 4 ) {
                fail( ok, "fixture: four columns on annotation-columns.xml, got " + tp.annotationColumnCountForTest() );
                return;
            }
            final String at = "strip, symbol, bar and text at 85 x 130 mm";
            export( tp, 85, 130, () -> {
                final int[] w = widths( tp );
                if ( !tp.annotationColumnsNarrowedForTest() || ( w[ 0 ] >= wanted( tp, 0 ) ) || ( w[ 1 ] >= wanted( tp, 1 ) )
                        || ( w[ 0 ] != w[ 1 ] ) ) {
                    fail( ok, at + ": the strip and the symbol column narrowed alike, got " + w[ 0 ] + " of "
                            + wanted( tp, 0 ) + " and " + w[ 1 ] + " of " + wanted( tp, 1 ) );
                }
                if ( ( w[ 2 ] != wanted( tp, 2 ) ) || ( w[ 3 ] != wanted( tp, 3 ) ) ) {
                    fail( ok, at + ": the bar (its width is its scale) and the text column keep their widths, got "
                            + w[ 2 ] + " of " + wanted( tp, 2 ) + " and " + w[ 3 ] + " of " + wanted( tp, 3 ) );
                }
                final Font small = tp.getMainPanel().getTreeFontSet().getSmallFont();
                if ( small.getSize2D() <= 6f ) {
                    fail( ok, "fixture: 12 pt labels on this page, a small font over 6 pt, got " + small.getSize2D() );
                }
                final float header = tp.annotationHeaderFontSizeForTest();
                if ( !( header < small.getSize2D() ) || ( header < 6f ) ) {
                    fail( ok, at + ": the headers drawn smaller than the " + small.getSize2D()
                            + " pt small font to fit the narrowed columns, not below 6 pt, got " + header );
                }
                headersApart( ok, at, tp );
                drawnHeaderLength( ok, at, tp, 85, 130, false );
                // the band kept above the tree for the headers shrinks with them
                final FontRenderContext frc = new FontRenderContext( null, true, true );
                double longest = 0;
                for( int i = 0; i < 4; ++i ) {
                    longest = Math.max( longest, small.getStringBounds( tp.annotationColumnsForTest().getColumn( i )
                            .getHeader(), frc ).getWidth() );
                }
                if ( tp.annotationHeaderTopReserveForTest() >= longest ) {
                    fail( ok, at + ": the band above the tree is measured in the headers' smaller font -- less than the"
                            + " longest header in the small font, " + longest + " -- got "
                            + tp.annotationHeaderTopReserveForTest() );
                }
            } );
            // ROOT-TOP: the same columns as bands below the tips, the headers upright beside them
            tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_TOP );
            try {
                export( tp, 130, 85, () -> { // root-top: the depth runs down the page, the rows across it
                    if ( !tp.annotationColumnsNarrowedForTest()
                            || !( tp.annotationHeaderFontSizeForTest() < tp.getMainPanel().getTreeFontSet().getSmallFont()
                                    .getSize2D() ) ) {
                        fail( ok, "root-top " + at + ": precondition: the strip and symbol narrowed, the headers smaller" );
                        return;
                    }
                    drawnHeaderLength( ok, "root-top " + at, tp, 130, 85, true );
                } );
            }
            finally {
                tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_LEFT );
            }
        } );
    }

    // ---- heat-map and matrix columns ------------------------------------------------------------------------------

    private static void heatMaps( final boolean[] ok ) throws Exception {
        final Phylogeny phy = FigureRenderer.readTrees( new File( "forester/demo/heatmap-matrix.xml" ) )[ 0 ];
        withWindow( phy, ok, ( mf, tp ) -> {
            showRootLeft( mf, tp );
            final List<AnnotationColumns.ColumnSpec> specs = new ArrayList<>();
            for( int i = 1; i <= 6; ++i ) {
                specs.add( new AnnotationColumns.ColumnSpec( "data:s" + i, ( i <= 3 ) ? AnnotationColumns.Type.HEATMAP
                        : AnnotationColumns.Type.MATRIX ) );
            }
            tp.setAnnotationColumns( specs );
            if ( tp.annotationColumnCountForTest() != 6 ) {
                fail( ok, "fixture: six columns on heatmap-matrix.xml, got " + tp.annotationColumnCountForTest() );
                return;
            }
            export( tp, 76.2, 130, () -> {
                final int[] w = widths( tp );
                if ( !tp.annotationColumnsNarrowedForTest() || !allEqual( w ) || ( w[ 0 ] >= wanted( tp, 0 ) ) ) {
                    fail( ok, "heat maps at 76 x 130 mm: the three heat-map and three matrix columns narrowed alike, got "
                            + java.util.Arrays.toString( w ) + " of " + wanted( tp, 0 ) );
                }
                // the headers no smaller than they must be: apart at their size, and a point larger they would not be
                final float size = tp.annotationHeaderFontSizeForTest();
                final float small = tp.getMainPanel().getTreeFontSet().getSmallFont().getSize2D();
                if ( !( size < small ) ) {
                    fail( ok, "heat maps at 76 x 130 mm: fixture: the headers drawn smaller than the " + small + " pt small font,"
                            + " got " + size );
                }
                else if ( ( minHeaderGap( tp, size ) < 0.99 ) || ( minHeaderGap( tp, size + 1f ) >= 0.99 ) ) {
                    fail( ok, "heat maps at 76 x 130 mm: the headers at the largest size that keeps them a point apart -- "
                            + size + " pt keeps " + minHeaderGap( tp, size ) + ", " + ( size + 1f ) + " pt "
                            + minHeaderGap( tp, size + 1f ) );
                }
            } );
            // WHERE THE TREE HAS ITS SHARE, NOTHING CHANGES
            export( tp, 180, 130, () -> {
                if ( tp.grantedTreeWidthForTest() < share( tp, 180 ) ) {
                    fail( ok, "fixture: at 180 x 130 mm the tree has its share beside the six columns" );
                }
                final float small = tp.getMainPanel().getTreeFontSet().getSmallFont().getSize2D();
                if ( tp.annotationColumnsNarrowedForTest() || ( tp.annotationColumnWidthForTest( 0 ) != wanted( tp, 0 ) )
                        || ( tp.annotationHeaderFontSizeForTest() != small ) ) {
                    fail( ok, "heat maps at 180 x 130 mm: the tree has its share -- columns and headers as they were, got "
                            + java.util.Arrays.toString( widths( tp ) ) + ", headers " + tp.annotationHeaderFontSizeForTest()
                            + " pt" );
                }
            } );
        } );
    }

    // ---- helpers --------------------------------------------------------------------------------------------------

    /**
     * Whether the narrowed symbol column's header (column 1) is DRAWN in the headers' font: the length of its ink in a
     * render (legends left out) is the header's length in that font, not in the small font. Root-left the header reads
     * upwards above its column, root-top it stands beside its band; either way one end is pinned beside the first cell
     * and the other moves with the font, so the run of ink through the header's centre measures the font it was drawn
     * in.
     */
    private static void drawnHeaderLength( final boolean[] ok, final String at, final TreePanel tp, final double w_mm,
                                           final double h_mm, final boolean upright ) {
        final double scale = 4.0;
        final ExportSizeSpec s = spec( w_mm, h_mm );
        tp.paintLegendsForTest( false );
        final java.awt.image.BufferedImage img;
        try {
            img = AptxUtil.renderPhylogenyToImage( s.layoutWidthPt(), s.layoutHeightPt(), tp, tp.getOptions(), false,
                                                   scale, false );
        }
        finally {
            tp.paintLegendsForTest( true );
        }
        final String header = tp.annotationColumnsForTest().getColumn( 1 ).getHeader();
        final FontRenderContext frc = new FontRenderContext( null, true, true );
        final Font small = tp.getMainPanel().getTreeFontSet().getSmallFont();
        final double want = small.deriveFont( tp.annotationHeaderFontSizeForTest() ).createGlyphVector( frc, header )
                .getVisualBounds().getWidth();
        final double in_small = small.createGlyphVector( frc, header ).getVisualBounds().getWidth();
        if ( ( in_small - want ) < 4 ) {
            fail( ok, at + ": fixture: \"" + header + "\" is " + want + " pt long in the headers' font and " + in_small
                    + " in the small font -- too close to tell apart" );
            return;
        }
        final java.awt.Point c = tp.annotationHeaderMidpointForTest( 1 );
        final int w = tp.annotationColumnWidthForTest( 1 );
        final double length;
        if ( upright ) {
            // across the band: the column's width either side of the header's centre; along it: the run through c
            length = inkRun( img, scale, c.y - ( w / 2.0 ) - 1, c.y + ( w / 2.0 ) + 2, false, c.x );
        }
        else {
            // across the column; along it, the run through the middle of where the header must stand
            final double row_top = tp.tipRowBandsForTest()[ 0 ][ 0 ];
            length = inkRun( img, scale, c.x - ( w / 2.0 ) - 1, c.x + ( w / 2.0 ) + 2, true, row_top - 3 - ( want / 2 ) );
        }
        if ( Math.abs( length - want ) > 1.5 ) {
            fail( ok, at + ": \"" + header + "\" drawn in the headers' " + tp.annotationHeaderFontSizeForTest()
                    + " pt font, " + want + " pt long (" + in_small + " in the small font), its ink runs " + length );
        }
    }

    /**
     * The length (pt) of the run of ink through {@code centre} along one axis of a render at {@code scale}: positions
     * with core ink anywhere in [{@code lo}, {@code hi}] across, joined over gaps under 1.5 pt (between letters, a
     * word space); -1 when there is no ink within 2 pt of the centre.
     */
    private static double inkRun( final java.awt.image.BufferedImage img, final double scale, final double lo,
                                  final double hi, final boolean along_y, final double centre ) {
        final int n = along_y ? img.getHeight() : img.getWidth();
        final boolean[] ink = new boolean[ n ];
        final int a = (int) Math.max( 0, Math.floor( lo * scale ) );
        final int b = (int) Math.min( ( along_y ? img.getWidth() : img.getHeight() ) - 1, Math.ceil( hi * scale ) );
        for( int p = 0; p < n; ++p ) {
            for( int q = a; ( q <= b ) && !ink[ p ]; ++q ) {
                final int rgb = along_y ? img.getRGB( q, p ) : img.getRGB( p, q );
                ink[ p ] = ( ( ( rgb >> 16 ) & 0xFF ) < 0xE8 ) || ( ( ( rgb >> 8 ) & 0xFF ) < 0xE8 ) || ( ( rgb & 0xFF ) < 0xE8 );
            }
        }
        final int c = (int) Math.round( centre * scale );
        int start = -1;
        for( int d = 0; ( d <= ( 2 * scale ) ) && ( start < 0 ); ++d ) {
            if ( ( ( c - d ) >= 0 ) && ( ( c - d ) < n ) && ink[ c - d ] ) {
                start = c - d;
            }
            else if ( ( ( c + d ) >= 0 ) && ( ( c + d ) < n ) && ink[ c + d ] ) {
                start = c + d;
            }
        }
        if ( start < 0 ) {
            return -1;
        }
        final int join = (int) Math.round( 1.5 * scale );
        int first = start;
        int last = start;
        for( int p = start, gap = 0; ( p >= 0 ) && ( gap <= join ); --p ) {
            if ( ink[ p ] ) {
                first = p;
                gap = 0;
            }
            else {
                ++gap;
            }
        }
        for( int p = start, gap = 0; ( p < n ) && ( gap <= join ); ++p ) {
            if ( ink[ p ] ) {
                last = p;
                gap = 0;
            }
            else {
                ++gap;
            }
        }
        return ( ( last - first ) + 1 ) / scale;
    }

    /** Whether the drawn headers' ink keeps a point's clearance from each neighbour's (see {@link #minHeaderGap}). */
    private static void headersApart( final boolean[] ok, final String at, final TreePanel tp ) {
        final double gap = minHeaderGap( tp, tp.annotationHeaderFontSizeForTest() );
        if ( gap < 0.99 ) {
            fail( ok, at + ": neighbouring headers a point apart at the least, got " + gap + " (headers at "
                    + tp.annotationHeaderFontSizeForTest() + " pt)" );
        }
    }

    /**
     * The least clearance (pt) between the ink of two neighbouring headers drawn at {@code size}: measured here, per
     * pair, from the glyphs of the two headers, at the spacing of their columns' centres (rotated to read upwards, a
     * header's ink lies across its column from centre + offset + top to centre + offset + bottom, the same offset for
     * every header). Infinite when no two neighbours have a header.
     */
    private static double minHeaderGap( final TreePanel tp, final float size ) {
        final Font font = tp.getMainPanel().getTreeFontSet().getSmallFont().deriveFont( size );
        final FontRenderContext frc = new FontRenderContext( null, true, true );
        double min = Double.POSITIVE_INFINITY;
        for( int i = 0; ( i + 1 ) < tp.annotationColumnCountForTest(); ++i ) {
            final String a = tp.annotationColumnsForTest().getColumn( i ).getHeader();
            final String b = tp.annotationColumnsForTest().getColumn( i + 1 ).getHeader();
            if ( a.isEmpty() || b.isEmpty() ) {
                continue;
            }
            final Rectangle2D ink_a = font.createGlyphVector( frc, a ).getVisualBounds();
            final Rectangle2D ink_b = font.createGlyphVector( frc, b ).getVisualBounds();
            final double pitch = tp.annotationHeaderMidpointForTest( i + 1 ).x - tp.annotationHeaderMidpointForTest( i ).x;
            min = Math.min( min, ( pitch + ink_b.getMinY() ) - ink_a.getMaxY() );
        }
        return min;
    }

    /** Whether the last column ends on the page. */
    private static void onPage( final boolean[] ok, final String at, final TreePanel tp, final double w_mm ) {
        final int last = tp.annotationColumnCountForTest() - 1;
        final double right = tp.annotationHeaderMidpointForTest( last ).x + ( tp.annotationColumnWidthForTest( last ) / 2.0 );
        final int page = spec( w_mm, w_mm ).layoutWidthPt();
        if ( right > page ) {
            fail( ok, at + ": the columns end on the page (" + page + " pt wide), the last at " + right );
        }
    }

    /** The tree's drawn depth: the deepest tip's x from the root's (the depth axis in every rectangular orientation). */
    private static double treeDepth( final TreePanel tp ) {
        final Phylogeny phy = tp.getPhylogeny();
        double max = 0;
        for( final PhylogenyNode t : phy.getExternalNodes() ) {
            max = Math.max( max, t.getXcoord() - phy.getRoot().getXcoord() );
        }
        return max;
    }

    /** The tree's share of a page {@code w_mm} wide (the depth axis less its fixed margin, as the width budget has it). */
    private static int share( final TreePanel tp, final double w_mm ) {
        final int usable = spec( w_mm, w_mm ).layoutWidthPt() - 40;
        return (int) Math.round( usable * tp.getOptions().getTreeWidthShare() );
    }

    private static int[] widths( final TreePanel tp ) {
        final int[] w = new int[ tp.annotationColumnCountForTest() ];
        for( int i = 0; i < w.length; ++i ) {
            w[ i ] = tp.annotationColumnWidthForTest( i );
        }
        return w;
    }

    private static int wanted( final TreePanel tp, final int col ) {
        return tp.annotationColumnWidthWantedForTest( col );
    }

    private static boolean allEqual( final int[] w ) {
        for( final int x : w ) {
            if ( x != w[ 0 ] ) {
                return false;
            }
        }
        return w.length > 0;
    }

    private static ExportSizeSpec spec( final double w_mm, final double h_mm ) {
        return new ExportSizeSpec( ExportSizeSpec.Unit.MILLIMETERS, w_mm, h_mm, 300 );
    }

    /** Lays the tree out for a page as the exporters do and paints it (the paint places the nodes), runs
     *  {@code body}, and restores the window. */
    private static void export( final TreePanel tp, final double w_mm, final double h_mm, final Runnable body ) {
        final ExportSizeSpec s = spec( w_mm, h_mm );
        final int[] token = tp.layoutForExportSize( s.layoutWidthPt(), s.layoutHeightPt() );
        try {
            AptxUtil.renderPhylogenyToImage( s.layoutWidthPt(), s.layoutHeightPt(), tp, tp.getOptions(), false, 1.0,
                                             false );
            body.run();
        }
        finally {
            tp.restoreLayoutAfterExport( token );
        }
    }

    private static void showRootLeft( final MainFrame mf, final TreePanel tp ) {
        mf.typeChanged( mf._rectangular_type_cbmi );
        tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_LEFT );
        mf.getMainPanel().getControlPanel().showWhole();
    }

    private interface Body {

        void run( MainFrame mf, TreePanel tp ) throws Exception;
    }

    /** Opens {@code phy} as aptx_render does (the legend column on) and runs {@code body} on the event thread. */
    private static void withWindow( final Phylogeny phy, final boolean[] ok, final Body body ) throws Exception {
        final MainFrame[] mf = new MainFrame[ 1 ];
        try {
            SwingUtilities.invokeAndWait( () -> {
                try {
                    mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration(),
                                                                   "annotation columns on a small page" );
                    mf[ 0 ]._window.setLocation( -32000, -32000 );
                    final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                    tp.setReserveLegendColumn( true );
                    body.run( mf[ 0 ], tp );
                }
                catch ( final Throwable t ) {
                    fail( ok, "unexpected: " + t );
                    t.printStackTrace();
                }
            } );
        }
        finally {
            if ( mf[ 0 ] != null ) {
                SwingUtilities.invokeAndWait( () -> mf[ 0 ].dispose() );
            }
        }
    }

    private static void fail( final boolean[] ok, final String message ) {
        ok[ 0 ] = false;
        System.out.println( "  [AnnotationColumnsSmallPageTest] " + message );
    }
}
