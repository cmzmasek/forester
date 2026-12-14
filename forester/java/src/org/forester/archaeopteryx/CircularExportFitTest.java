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
import java.io.File;
import java.nio.file.Files;

import javax.swing.SwingUtilities;

import org.forester.archaeopteryx.tools.NodeDataImporter;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;

/**
 * CIRCLE ON A PAGE ({@code TreePanel.fitCircularRingsToExport}; Christian, 2026-12-14, "narrow rings, drop names"): in
 * a fixed-size circular export the tree keeps its share of the radius, the tip labels shrink to what the share leaves
 * (down to 6 pt, then they are cut), and the annotation rings take what the labels leave -- thinner than their names
 * need where they must, and then without names. The 18-ring clustergram was a dot at 85 and at 180 x 130 mm.
 * <ul>
 * <li><b>the tree keeps its share:</b> the clustergram at 180 x 130 mm -- where its rings at their own widths need
 * more than the radius outside the tree's share -- draws its tip ring at no less than the share of the radius, the
 * rings narrowed, the last ring inside the page; too thin for their names, the names left out, and the export's
 * report says labels were hidden. At 85 x 85 mm not even the rings at their thinnest leave the tree its share beside
 * the labels: the rings at 2 px, the tree still a circle (a fifth of the radius at least, where it was a dot);</li>
 * <li><b>long names:</b> the clustergram with long tip names at 180 x 130 mm still keeps the tree its share -- the
 * labels cut at what the share of the whole radius leaves beside the rings; and over names of every length, wherever
 * the page settles above the smallest size no name is cut;</li>
 * <li><b>more rings than room:</b> the 40-ring pangenome at 85 mm keeps its rings at 2 px, the thinnest;</li>
 * <li><b>names where they fit:</b> at 250 x 250 mm the rings are narrowed and still carry their names; and where only
 * the ring names are left out (the 8-tip heat-map demo, 6 rings, 85 mm) the export says labels were hidden;</li>
 * <li><b>labels smaller before cut:</b> the bat demo at 85 x 85 mm draws its labels under the user's 12 pt, and at the
 * size it settles on -- above the smallest -- no label is cut; and chosen one size larger, the page comes back to that
 * size (the largest that fits);</li>
 * <li><b>not the window:</b> the circular clustergram in the window keeps its rings and their names.</li>
 * </ul>
 */
public final class CircularExportFitTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "CircularExportFit: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        final boolean[] ok = { true };
        try {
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
                fail( ok, "fixture: the table reaches every tip of the clustergram demo, got " + with_data );
            }
            else {
                withTree( ok, cg, ( mf, tp ) -> {
                    mf.applyClustergramPreset();
                    if ( tp.annotationColumnCountForTest() != 18 ) {
                        fail( ok, "fixture: View > Clustergram shows 18 columns, got " + tp.annotationColumnCountForTest() );
                        return;
                    }
                    mf.typeChanged( mf._circular_type_cbmi );
                    mf.getMainPanel().getControlPanel().showWhole();
                    treeKeepsItsShare( ok, tp, new double[] { 180, 130 }, true );
                    // at 85 mm not even the rings at their thinnest and the labels' least room leave the tree its share:
                    // the rings at their thinnest, the tree still a circle
                    treeKeepsItsShare( ok, tp, new double[] { 85, 85 }, false );
                    namesWhereTheyFit( ok, tp );
                    notTheWindow( ok, mf, tp );
                } );
            }
            // LONG NAMES beside the rings: the labels cut where the tree's share of the whole radius leaves them, not
            // at a share of what the rings leave (which took a share of the rings' width out of the tree's)
            final Phylogeny long_names = withTable( "sparse-accessory-genome" );
            for( final PhylogenyNode t : long_names.getExternalNodes() ) {
                t.setName( t.getName() + "_isolate_from_a_long_named_clinical_sample" );
            }
            withTree( ok, long_names, ( mf, tp ) -> {
                mf.applyClustergramPreset();
                // whole names (Shorten Labels would cut them to 18 characters, which fit without a cut)
                mf.getMainPanel().getControlPanel().setCheckbox( DisplayOption.SHORTEN_LABELS, false );
                mf.typeChanged( mf._circular_type_cbmi );
                mf.getMainPanel().getControlPanel().showWhole();
                export( tp, new double[] { 180, 130 }, () -> {
                    final int whole = tp.longestWholeTipLabelForTest();
                    final int reach = tp.tipLabelReachForTest();
                    final int size = mf.getMainPanel().getTreeFontSet().getLargeFont().getSize();
                    if ( whole <= reach ) {
                        fail( ok, "long names circular 180 x 130 mm: fixture: the names, whole, outreach their room ("
                                + whole + " vs " + reach + ")" );
                    }
                    else if ( size > tp.autofitMinFontSizeForTest() ) {
                        fail( ok, "long names circular 180 x 130 mm: the names cut at " + size + " pt -- smaller first,"
                                + " cut only at the smallest size" );
                    }
                } );
                treeKeepsItsShare( ok, tp, new double[] { 180, 130 }, true );
            } );
            // NAMES OF EVERY LENGTH beside the rings: wherever the page settles above the smallest size, no name is cut
            // (sized against the room beside the rings at their thinnest, not the whole band outside the tree's share)
            int exercised = 0;
            for( int extra = 2; extra <= 24; extra += 2 ) {
                final Phylogeny named = withTable( "sparse-accessory-genome" );
                final String suffix = "_" + "abcdefghijklmnopqrstuvwxyz".substring( 0, extra );
                for( final PhylogenyNode t : named.getExternalNodes() ) {
                    t.setName( t.getName() + suffix );
                }
                final int[] seen = new int[ 1 ];
                final int extra_chars = extra;
                withTree( ok, named, ( mf, tp ) -> {
                    mf.applyClustergramPreset();
                    mf.getMainPanel().getControlPanel().setCheckbox( DisplayOption.SHORTEN_LABELS, false );
                    mf.typeChanged( mf._circular_type_cbmi );
                    mf.getMainPanel().getControlPanel().showWhole();
                    final int user = mf.getMainPanel().getTreeFontSet().getUserFontSize();
                    export( tp, new double[] { 180, 130 }, () -> {
                        final int size = mf.getMainPanel().getTreeFontSet().getLargeFont().getSize();
                        if ( ( size < user ) && ( size > tp.autofitMinFontSizeForTest() ) ) {
                            seen[ 0 ] = 1;
                            if ( tp.longestWholeTipLabelForTest() > tp.tipLabelReachForTest() ) {
                                fail( ok, "names +" + extra_chars + " circular 180 x 130 mm: cut at " + size
                                        + " pt -- smaller first, cut only at the smallest size" );
                            }
                        }
                    } );
                } );
                exercised += seen[ 0 ];
            }
            if ( exercised == 0 ) {
                fail( ok, "NOT EXERCISED -- no name length settled between the user's size and the smallest" );
            }
            // MORE RINGS THAN ROOM: the 40-column pangenome at 85 mm, its rings at their thinnest outgrowing the band
            // outside the tree's share -- they stay at 2 px, not thinner
            withTree( ok, withTable( "pangenome-presence-absence" ), ( mf, tp ) -> {
                mf.applyClustergramPreset();
                mf.typeChanged( mf._circular_type_cbmi );
                mf.getMainPanel().getControlPanel().showWhole();
                export( tp, new double[] { 85, 85 }, () -> {
                    final int n = tp.annotationColumnCountForTest();
                    boolean at_two = n == 40;
                    for( int i = 0; i < n; ++i ) {
                        at_two &= tp.annotationColumnWidthForTest( i ) == 2;
                    }
                    if ( !at_two ) {
                        fail( ok, "pangenome circular 85 mm: its 40 rings at 2 px, the thinnest" );
                    }
                } );
            } );
            // ONLY THE RING NAMES LEFT OUT: the heat-map demo's 8 tips all keep their labels at 85 mm, its 6 rings are
            // too thin for their names -- the report says labels were hidden for those alone
            withTree( ok, FigureRenderer.readTrees( new File( "forester/demo/heatmap-matrix.xml" ) )[ 0 ], ( mf, tp ) -> {
                final java.util.List<AnnotationColumns.ColumnSpec> specs = new java.util.ArrayList<>();
                for( int i = 1; i <= 6; ++i ) {
                    specs.add( new AnnotationColumns.ColumnSpec( "data:s" + i, AnnotationColumns.Type.MATRIX ) );
                }
                tp.setAnnotationColumns( specs );
                mf.typeChanged( mf._circular_type_cbmi );
                mf.getMainPanel().getControlPanel().showWhole();
                export( tp, new double[] { 85, 85 }, () -> {
                    if ( !tp.ringNamesHiddenForTest() || ( tp.radialLabelsHiddenForTest() != 0 ) ) {
                        fail( ok, "heat maps circular 85 mm: fixture: the ring names left out ("
                                + tp.ringNamesHiddenForTest() + "), every tip and clade label drawn ("
                                + tp.radialLabelsHiddenForTest() + " left out)" );
                    }
                    else if ( !tp.labelsDynamicallyHidden() ) {
                        fail( ok, "heat maps circular 85 mm: only the ring names left out, and the export's report would"
                                + " not say labels were hidden" );
                    }
                } );
            } );
            withTree( ok, FigureRenderer.readTrees( new File( "forester/demo/bat-phylogeny.xml" ) )[ 0 ], ( mf, tp ) -> {
                mf.typeChanged( mf._circular_type_cbmi );
                mf.getMainPanel().getControlPanel().showWhole();
                labelsSmallerBeforeCut( ok, mf, tp );
            } );
        }
        catch ( final Throwable t ) {
            fail( ok, "unexpected: " + t );
            t.printStackTrace();
        }
        return ok[ 0 ];
    }

    private static void treeKeepsItsShare( final boolean[] ok, final TreePanel tp, final double[] mm,
                                           final boolean full_share ) {
        final String at = "clustergram circular " + (int) mm[ 0 ] + " x " + (int) mm[ 1 ] + " mm";
        export( tp, mm, () -> {
            final double share = tp.getOptions().getTreeWidthShare();
            final double[] r = tp.circularRingsForTest(); // {tip ring, the radius the share is of, the last ring's edge}
            int wanted = 0;
            for( int i = 0; i < tp.annotationColumnCountForTest(); ++i ) {
                wanted += tp.annotationColumnWidthWantedForTest( i );
            }
            if ( wanted <= ( ( 1.0 - share ) * r[ 1 ] ) ) {
                fail( ok, at + ": fixture: the rings at their own widths (" + wanted + ") need more than the radius outside"
                        + " the tree's share (" + ( ( 1.0 - share ) * r[ 1 ] ) + ")" );
                return;
            }
            if ( full_share && ( r[ 0 ] < ( ( share * r[ 1 ] ) - 2 ) ) ) {
                fail( ok, at + ": the tip ring at " + r[ 0 ] + ", under the tree's share of " + r[ 1 ] + " ("
                        + ( share * r[ 1 ] ) + ")" );
            }
            if ( !full_share ) {
                if ( r[ 0 ] < ( 0.2 * r[ 1 ] ) ) {
                    fail( ok, at + ": the tree a circle, its tip ring at least a fifth of the radius " + r[ 1 ] + ", got "
                            + r[ 0 ] );
                }
                final int[] w = new int[ tp.annotationColumnCountForTest() ];
                boolean thinnest = true;
                for( int i = 0; i < w.length; ++i ) {
                    thinnest &= tp.annotationColumnWidthForTest( i ) == 2;
                }
                if ( !thinnest ) {
                    fail( ok, at + ": the tree under its share, the rings at their thinnest (2 px)" );
                }
            }
            if ( !tp.annotationColumnsNarrowedForTest() ) {
                fail( ok, at + ": the rings narrowed" );
            }
            if ( r[ 2 ] > ( r[ 1 ] + 1 ) ) {
                fail( ok, at + ": the last ring ends at " + r[ 2 ] + ", past the radius the page has (" + r[ 1 ] + ")" );
            }
            if ( !tp.ringNamesHiddenForTest() ) {
                fail( ok, at + ": rings this thin carry no names" );
            }
            else if ( !tp.labelsDynamicallyHidden() ) {
                fail( ok, at + ": the ring names left out, and the export's report would not say labels were hidden" );
            }
        } );
    }

    private static void namesWhereTheyFit( final boolean[] ok, final TreePanel tp ) {
        export( tp, new double[] { 250, 250 }, () -> {
            if ( !tp.annotationColumnsNarrowedForTest() ) {
                fail( ok, "clustergram circular 250 mm: fixture: the rings narrowed" );
            }
            else if ( tp.ringNamesHiddenForTest() ) {
                fail( ok, "clustergram circular 250 mm: rings wide enough for their names carry them" );
            }
        } );
    }

    private static void notTheWindow( final boolean[] ok, final MainFrame mf, final TreePanel tp ) {
        mf.getMainPanel().getControlPanel().showWhole();
        tp.calcParametersForPainting( tp.getWidth(), tp.getHeight() );
        if ( tp.annotationColumnsNarrowedForTest() || tp.ringNamesHiddenForTest() ) {
            fail( ok, "the circular clustergram in the window keeps its rings and their names" );
        }
    }

    private static void labelsSmallerBeforeCut( final boolean[] ok, final MainFrame mf, final TreePanel tp ) {
        final TreeFontSet fonts = mf.getMainPanel().getTreeFontSet();
        final int user = fonts.getUserFontSize();
        final double[] mm = { 85, 85 };
        final int[] settled = new int[ 1 ];
        export( tp, mm, () -> {
            settled[ 0 ] = fonts.getLargeFont().getSize();
            final int min = tp.autofitMinFontSizeForTest();
            if ( settled[ 0 ] >= user ) {
                fail( ok, "bat circular 85 mm: fixture: labels drawn under the user's " + user + " pt, got " + settled[ 0 ] );
            }
            else if ( settled[ 0 ] > min ) {
                final int whole = tp.longestWholeTipLabelForTest();
                final int reach = tp.tipLabelReachForTest();
                if ( whole > reach ) {
                    fail( ok, "bat circular 85 mm: at " + settled[ 0 ] + " pt (over the smallest) the widest label, "
                            + whole + " px whole, is cut at " + reach );
                }
            }
        } );
        // the largest size that fits: chosen one size larger, the page comes back to it
        final int one_above = settled[ 0 ] + (int) TreeFontSet.FONT_SIZE_CHANGE_STEP;
        final ControlPanel cp = mf.getMainPanel().getControlPanel();
        setSlider( cp, one_above );
        try {
            final int[] got = new int[ 1 ];
            export( tp, mm, () -> got[ 0 ] = fonts.getLargeFont().getSize() );
            if ( got[ 0 ] != settled[ 0 ] ) {
                fail( ok, "bat circular 85 mm: from " + user + " pt the page settled at " + settled[ 0 ] + ", from "
                        + one_above + " at " + got[ 0 ] + " -- not the largest size that fits" );
            }
        }
        finally {
            setSlider( cp, user );
        }
    }

    /** A demo tree with its table joined to the tips by name. */
    private static Phylogeny withTable( final String demo ) throws Exception {
        final Phylogeny phy = FigureRenderer.readTrees( new File( "forester/demo/" + demo + ".xml" ) )[ 0 ];
        final NodeDataImporter.Table table = NodeDataImporter.parseTable( Files
                .readString( new File( "forester/demo/" + demo + ".tsv" ).toPath() ) );
        NodeDataImporter.apply( phy, table, table.defaultKeyColumn(), NodeDataImporter.MatchBy.TIP_NAME );
        return phy;
    }

    private static void setSlider( final ControlPanel cp, final int size ) {
        if ( cp.getFontSizeSliderValue() == size ) {
            cp.setFontSizeSliderValue( size + 1 );
        }
        cp.setFontSizeSliderValue( size );
    }

    /** Lays the page out as the exporters do, renders it (scale 1), runs {@code body} while it is laid out. */
    private static void export( final TreePanel tp, final double[] mm, final Runnable body ) {
        final ExportSizeSpec s = new ExportSizeSpec( ExportSizeSpec.Unit.MILLIMETERS, mm[ 0 ], mm[ 1 ], 300 );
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

    private interface Body {

        void run( MainFrame mf, TreePanel tp ) throws Exception;
    }

    private static void withTree( final boolean[] ok, final Phylogeny phy, final Body body ) throws Exception {
        final MainFrame[] mf = new MainFrame[ 1 ];
        try {
            SwingUtilities.invokeAndWait( () -> {
                try {
                    mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration(),
                                                                   "circle on a page" );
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
        System.out.println( "  [CircularExportFitTest] " + message );
    }
}
