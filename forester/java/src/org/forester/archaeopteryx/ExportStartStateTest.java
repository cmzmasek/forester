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

import java.awt.GraphicsEnvironment;
import java.awt.image.BufferedImage;
import java.io.File;
import java.nio.file.Files;
import java.util.Arrays;

import javax.swing.SwingUtilities;

import org.forester.archaeopteryx.tools.NodeDataImporter;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;

/**
 * Every fixed-size export starts from the same state ({@code TreePanel.layoutForExportSize}, "EVERY EXPORT FROM THE
 * USER'S FONT"): the page depends on the tree, its settings and the page size -- not on the window it was made from.
 * Until 2026-12-14 the export's label fit started from the size the window's own fit had left the labels at, and
 * judged the legend column and the labels' room at that size only: from a 500 x 400 window the clade-boxes demo
 * came out at 180 x 130 mm with 12 pt labels, from the program's own window with 6 pt; the clustergram kept its
 * legend column from one window and gave it up from another.
 * <ul>
 * <li><b>the window:</b> the same page, pixel for pixel, exported after the window was laid out at 500 x 400,
 * 900 x 700 and 1500 x 1100 -- each from the user's font as the window is after an export -- in all five layouts, at
 * 85, 120 x 100 and 180 x 130 mm; and those windows DID leave the labels at different sizes for the export to start
 * from;</li>
 * <li><b>as if chosen:</b> an export whose labels the page shrank from the user's size to F is the page a user who
 * had chosen F gets (the size set through the font slider, as the user does); before, the legend column and the
 * labels' room were judged at the user's size and the labels then drawn smaller;</li>
 * <li><b>no smaller than it must:</b> chosen one size above F, the page still shrinks the labels to F -- F is the
 * largest size that fits, not merely one that does (where F + 1 is a size the fit shrinks from at all: it leaves a
 * label font of 7 pt or less alone).</li>
 * </ul>
 * Fixtures: the clade-boxes and tree-properties demos, and the clustergram (the sparse-accessory-genome demo and its
 * table, View &gt; Clustergram), each opened as aptx_render does (the legend column on).
 */
public final class ExportStartStateTest {

    private static final double[][] PAGES_MM = { { 85, 85 }, { 120, 100 }, { 180, 130 } };
    private static final int[][]    WINDOWS  = { { 500, 400 }, { 900, 700 }, { 1500, 1100 } };
    private static final String[]   LAYOUTS  = { "root-left", "root-top", "root-bottom", "circular", "unrooted" };

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "ExportStartState: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        final boolean[] ok = { true };
        try {
            fixture( ok, "clade-boxes", FigureRenderer.readTrees( new File( "forester/demo/clade-boxes.xml" ) )[ 0 ],
                     false );
            fixture( ok, "tree-properties",
                     FigureRenderer.readTrees( new File( "forester/demo/tree-properties.xml" ) )[ 0 ], false );
            final Phylogeny cg = FigureRenderer.readTrees( new File( "forester/demo/sparse-accessory-genome.xml" ) )[ 0 ];
            final NodeDataImporter.Table table = NodeDataImporter.parseTable( Files
                    .readString( new File( "forester/demo/sparse-accessory-genome.tsv" ).toPath() ) );
            NodeDataImporter.apply( cg, table, table.defaultKeyColumn(), NodeDataImporter.MatchBy.TIP_NAME );
            // (guarded: View > Clustergram on a tree without fields opens a message box)
            int with_data = 0;
            for( final PhylogenyNode t : cg.getExternalNodes() ) {
                if ( ( t.getNodeData().getProperties() != null ) && ( t.getNodeData().getProperties().size() > 0 ) ) {
                    ++with_data;
                }
            }
            if ( with_data != cg.getNumberOfExternalNodes() ) {
                fail( ok, "fixture: the table reaches every tip of the clustergram demo, got " + with_data + " of "
                        + cg.getNumberOfExternalNodes() );
            }
            else {
                fixture( ok, "clustergram", cg, true );
            }
        }
        catch ( final Throwable t ) {
            fail( ok, "unexpected: " + t );
            t.printStackTrace();
        }
        return ok[ 0 ];
    }

    private static void fixture( final boolean[] ok, final String name, final Phylogeny phy, final boolean clustergram )
            throws Exception {
        final MainFrame[] mf = new MainFrame[ 1 ];
        try {
            SwingUtilities.invokeAndWait( () -> {
                try {
                    mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration(),
                                                                   "export start state" );
                    mf[ 0 ]._window.setLocation( -32000, -32000 );
                    final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                    tp.setReserveLegendColumn( true );
                    if ( clustergram ) {
                        mf[ 0 ].applyClustergramPreset();
                        if ( tp.annotationColumnCountForTest() != 18 ) {
                            fail( ok, "fixture: View > Clustergram on the demo shows 18 columns, got "
                                    + tp.annotationColumnCountForTest() );
                            return;
                        }
                    }
                    run( ok, name, mf[ 0 ], tp );
                }
                catch ( final Throwable t ) {
                    fail( ok, name + ": unexpected: " + t );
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

    private static void run( final boolean[] ok, final String name, final MainFrame mf, final TreePanel tp ) {
        final TreeFontSet fonts = mf.getMainPanel().getTreeFontSet();
        final ControlPanel cp = mf.getMainPanel().getControlPanel();
        final int user = fonts.getUserFontSize();
        boolean windows_differed = false; // root-left: did the windows leave the labels at different sizes?
        int shrunk = 0; // pages that shrank the labels (the as-if-chosen check has something to compare)
        int above = 0; // ... and where one size above was checked too
        for( final String layout : LAYOUTS ) {
            show( mf, tp, layout );
            for( final double[] mm : PAGES_MM ) {
                final String at = name + " " + layout + " " + (int) mm[ 0 ] + " x " + (int) mm[ 1 ] + " mm";
                // ---- the window ----
                BufferedImage first = null;
                int first_start = -1;
                int settled = -1;
                final StringBuilder sizes = new StringBuilder();
                for( final int[] win : WINDOWS ) {
                    layOutAsWindow( tp, fonts, win[ 0 ], win[ 1 ] );
                    final int start = fonts.getLargeFont().getSize();
                    final int[] got = new int[ 1 ];
                    final BufferedImage page = export( tp, mm, () -> got[ 0 ] = fonts.getLargeFont().getSize() );
                    sizes.append( " " ).append( win[ 0 ] ).append( 'x' ).append( win[ 1 ] ).append( ": from " )
                            .append( start ).append( " pt to " ).append( got[ 0 ] ).append( " pt;" );
                    if ( first == null ) {
                        first = page;
                        first_start = start;
                        settled = got[ 0 ];
                    }
                    else {
                        if ( !samePixels( first, page ) ) {
                            fail( ok, at + ": the page differs with the window it was made from --" + sizes );
                        }
                        if ( ( start != first_start ) && layout.equals( "root-left" ) ) {
                            windows_differed = true;
                        }
                    }
                }
                // ---- as if chosen: the user's font set to the size the page settled on ----
                if ( settled < user ) {
                    ++shrunk;
                    final int[] got = new int[ 1 ];
                    final BufferedImage chosen = withUserFont( ok, at, cp, fonts, settled, () -> {
                        layOutAsWindow( tp, fonts, WINDOWS[ 0 ][ 0 ], WINDOWS[ 0 ][ 1 ] );
                        return export( tp, mm, () -> got[ 0 ] = fonts.getLargeFont().getSize() );
                    } );
                    if ( ( chosen != null ) && !samePixels( first, chosen ) ) {
                        fail( ok, at + ": the page shrank the labels from " + user + " to " + settled
                                + " pt, and differs from the page with " + settled + " pt chosen (which settled at "
                                + got[ 0 ] + " pt)" );
                    }
                    // ---- no smaller than it must: one size above, the page shrinks to the same size ----
                    final int one_above = settled + (int) TreeFontSet.FONT_SIZE_CHANGE_STEP;
                    if ( one_above > ( AptxConstants.LABEL_AUTOFIT_MIN_FONT_SIZE + TreeFontSet.FONT_SIZE_CHANGE_STEP ) ) {
                        ++above;
                        final int[] got_above = new int[ 1 ];
                        withUserFont( ok, at, cp, fonts, one_above, () -> {
                            layOutAsWindow( tp, fonts, WINDOWS[ 0 ][ 0 ], WINDOWS[ 0 ][ 1 ] );
                            return export( tp, mm, () -> got_above[ 0 ] = fonts.getLargeFont().getSize() );
                        } );
                        if ( got_above[ 0 ] != settled ) {
                            fail( ok, at + ": from " + user + " pt the page settled at " + settled + " pt, from "
                                    + one_above + " pt at " + got_above[ 0 ] + " -- " + settled
                                    + " pt is not the largest size that fits" );
                        }
                    }
                }
            }
        }
        if ( !windows_differed ) {
            fail( ok, name + ": NOT EXERCISED -- the windows left the labels at one size before every root-left export" );
        }
        if ( shrunk == 0 ) {
            fail( ok, name + ": NOT EXERCISED -- no page shrank the labels from the user's " + user + " pt" );
        }
        if ( above == 0 ) {
            fail( ok, name + ": NOT EXERCISED -- no page shrank the labels to 7 pt or more" );
        }
        System.out.println( "  [ExportStartStateTest] " + name + ": " + shrunk + " pages shrank the labels from "
                + user + " pt (" + above + " checked one size above)" );
    }

    /** Runs {@code body} with the user's font set to {@code size} through the font slider, as the user does, and
     *  sets it back the same way. Null if the slider did not take. */
    private static BufferedImage withUserFont( final boolean[] ok, final String at, final ControlPanel cp,
                                               final TreeFontSet fonts, final int size,
                                               final java.util.function.Supplier<BufferedImage> body ) {
        final int user = fonts.getUserFontSize();
        setSlider( cp, size );
        try {
            if ( fonts.getUserFontSize() != size ) {
                fail( ok, at + ": fixture: the font slider set " + fonts.getUserFontSize() + " pt, not " + size );
                return null;
            }
            return body.get();
        }
        finally {
            setSlider( cp, user );
            if ( fonts.getUserFontSize() != user ) {
                fail( ok, at + ": fixture: the font slider did not set the user's " + user + " pt back" );
            }
        }
    }

    /** Moves the font slider to {@code size}: through another value first when it shows that one already (the slider
     *  shows the DISPLAYED size, and a slider set to the value it has fires nothing). */
    private static void setSlider( final ControlPanel cp, final int size ) {
        if ( cp.getFontSizeSliderValue() == size ) {
            cp.setFontSizeSliderValue( size + 1 );
        }
        cp.setFontSizeSliderValue( size );
    }

    /** The panel laid out as a window of {@code w} x {@code h}, from the user's font, as restoreLayoutAfterExport
     *  lays the window out after an export. */
    private static void layOutAsWindow( final TreePanel tp, final TreeFontSet fonts, final int w, final int h ) {
        tp.setSize( w, h );
        fonts.setUserFontSize( fonts.getUserFontSize() );
        tp.calcParametersForPainting( w, h );
    }

    /** The page, laid out and rendered (scale 1) as the exporters do; {@code during} runs while it is laid out. */
    private static BufferedImage export( final TreePanel tp, final double[] mm, final Runnable during ) {
        final ExportSizeSpec s = new ExportSizeSpec( ExportSizeSpec.Unit.MILLIMETERS, mm[ 0 ], mm[ 1 ], 300 );
        final int[] token = tp.layoutForExportSize( s.layoutWidthPt(), s.layoutHeightPt() );
        try {
            during.run();
            return AptxUtil.renderPhylogenyToImage( s.layoutWidthPt(), s.layoutHeightPt(), tp, tp.getOptions(), false,
                                                    1.0, false );
        }
        finally {
            tp.restoreLayoutAfterExport( token );
        }
    }

    private static void show( final MainFrame mf, final TreePanel tp, final String layout ) {
        switch ( layout ) {
            case "root-left":
                mf.typeChanged( mf._rectangular_type_cbmi );
                tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_LEFT );
                break;
            case "root-top":
                mf.typeChanged( mf._rectangular_type_cbmi );
                tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_TOP );
                break;
            case "root-bottom":
                mf.typeChanged( mf._rectangular_type_cbmi );
                tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_BOTTOM );
                break;
            case "circular":
                tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_LEFT );
                mf.typeChanged( mf._circular_type_cbmi );
                break;
            default:
                tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_LEFT );
                mf.typeChanged( mf._unrooted_type_cbmi );
                break;
        }
        mf.getMainPanel().getControlPanel().showWhole();
    }

    private static boolean samePixels( final BufferedImage a, final BufferedImage b ) {
        if ( ( a == null ) || ( b == null ) || ( a.getWidth() != b.getWidth() ) || ( a.getHeight() != b.getHeight() ) ) {
            return false;
        }
        final int[] pa = a.getRGB( 0, 0, a.getWidth(), a.getHeight(), null, 0, a.getWidth() );
        final int[] pb = b.getRGB( 0, 0, b.getWidth(), b.getHeight(), null, 0, b.getWidth() );
        return Arrays.equals( pa, pb );
    }

    private static void fail( final boolean[] ok, final String message ) {
        ok[ 0 ] = false;
        System.out.println( "  [ExportStartStateTest] " + message );
    }
}
