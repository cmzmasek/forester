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
import java.awt.Point;
import java.awt.Rectangle;
import java.awt.image.BufferedImage;
import java.io.File;
import java.nio.file.Files;

import javax.swing.JFrame;
import javax.swing.SwingUtilities;

import org.forester.archaeopteryx.tools.NodeDataImporter;
import org.forester.phylogeny.Phylogeny;

/**
 * <b>Settings &gt; Layout &gt; Legend in Its Own Column</b>, on the case it exists for: a root-left clustergram whose
 * matrix runs to the right edge, where the legend's default corner sits on the annotation-column HEADERS and hides
 * the last of the gene names.
 * <p>
 * The two settings are asked the SAME question and must answer it the other way round. Both sides of the question are
 * production geometry, never this test's own idea of where either thing should be: the legend's real drawn bounds
 * ({@link TreePanel#getPropertyLegendBounds}, recorded by the paint itself), and the last column's header band -- its
 * x from {@link TreePanel#annotationColumnGrabPointForTest} (the point a click and a drag hit-test against), its
 * height from the layout's own {@code annotationHeaderTopReserve}.
 * <ul>
 * <li>OFF: the legend box overlaps that band. That is the bug, and it is asserted rather than assumed, so a layout
 * change that stopped the two colliding would fail here instead of quietly turning the check below into a no-op.</li>
 * <li>ON: it no longer does, the whole matrix ends left of the legend, and every column has moved left.</li>
 * </ul>
 * The fixture is the sparse accessory genome demo, joined with its table exactly as File &gt; Demo Trees does.
 * Headful; a green no-op when headless.
 */
public final class LegendColumnTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "LegendColumn: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        return legendColumnOk() & bottomRightLegendsCount() & roomAboveTree();
    }

    /**
     * WHERE THE COLUMN IS GIVEN UP, THE LEGEND GOES ABOVE THE TREE. The clustergram demo in the program's own
     * 900 x 900 window is that case: a column for the legend beside the 18 matrix columns would leave the tree no
     * room, so there is none, and at its top-right corner the legend stood on the column headers and the column
     * dendrogram (11 of 17 leaves hidden, 2026-12-10). The rows that hold those headers leave the strip above the tree
     * empty, and a legend that fits there goes there.
     * <p>
     * Measured as a DIFFERENCE, never against the rule's own rectangle: the same paint with the legend dragged to the
     * bottom-left corner must be identical over the headers and the dendrogram, and must have no ink where the legend
     * stood -- on screen and in an export. The strip itself is checked the same way: in the picture without the
     * legend it holds no ink at all (so it ends above the first row's labels and left of the first column). Then the
     * neighbours, each of which keeps the corner as before: a legend too TALL for the strip, one too WIDE for it, the
     * overview standing in it, and the setting turned off.
     */
    private static boolean roomAboveTree() {
        final boolean[] ok = { true };
        roomAboveTreeIn( ok, 900, 900, false ); // the program's own window size
        roomAboveTreeIn( ok, 640, 900, true ); // a narrow one: the only place a legend can be wider than the strip
        stackedInTheRoom( ok );
        return ok[ 0 ];
    }

    /**
     * TWO legends in the room: with long column names the header rows, and the strip beside them, are tall enough for
     * the Color-by legend and, under it, the clade boxes' legend -- stacked, the gap kept, neither on the other, both
     * in the strip. (At the demo's own names the strip holds one.) The names are long enough to leave room at the
     * size the window's label fit SETTLES on (9 pt here): until 2026-12-14 that fit flipped between 8 and 12 pt on
     * this tree, and a shorter suffix passed only on the 12 pt layouts.
     */
    private static void stackedInTheRoom( final boolean[] ok ) {
        final MainFrame[] mf = new MainFrame[ 1 ];
        try {
            final File dir = new File( System.getProperty( "user.dir" ), "forester/demo" );
            final Phylogeny phy = FigureRenderer.readTrees( new File( dir, "sparse-accessory-genome.xml" ) )[ 0 ];
            final String[] lines = Files.readString( new File( dir, "sparse-accessory-genome.tsv" ).toPath() )
                    .split( "\r?\n", -1 );
            final String[] header = lines[ 0 ].split( "\t" );
            for( int i = 1; i < header.length; ++i ) {
                header[ i ] = header[ i ] + "_accessory_locus_region_of_the_pangenome";
            }
            lines[ 0 ] = String.join( "\t", header );
            final NodeDataImporter.Table table = NodeDataImporter.parseTable( String.join( "\n", lines ) );
            NodeDataImporter.apply( phy, table, table.defaultKeyColumn(), NodeDataImporter.MatchBy.TIP_NAME );
            // two fields: the family the boxes show, and a source to colour by -- coloured by family too, the boxes'
            // legend would only repeat the Color-by legend and is not drawn (LegendRepeatTest), and two legends are
            // what is stacked here
            int i = 0;
            for( final org.forester.phylogeny.PhylogenyNode t : phy.getExternalNodes() ) {
                t.getNodeData().getProperties().addProperty( new org.forester.phylogeny.data.Property( "meta:family",
                        t.getName().startsWith( "Sma" ) ? "Yersiniaceae" : "Enterobacteriaceae", "", "xsd:string",
                        org.forester.phylogeny.data.Property.AppliesTo.NODE ) );
                t.getNodeData().getProperties().addProperty( new org.forester.phylogeny.data.Property( "meta:source",
                        ( ( i++ % 3 ) == 0 ) ? "clinical" : "environmental", "", "xsd:string",
                        org.forester.phylogeny.data.Property.AppliesTo.NODE ) );
            }
            SwingUtilities.invokeAndWait( () -> {
                mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration(),
                                                               "two legends above the tree" );
                mf[ 0 ]._window.setLocation( -32000, -32000 );
            } );
            final java.awt.Dimension got = TestWindows.settle( mf[ 0 ]._window, 900, 900 );
            if ( !got.equals( new java.awt.Dimension( 900, 900 ) ) ) {
                System.out.println( "  [LegendColumnTest] NOT CHECKED: two legends above the tree need a 900 x 900"
                        + " window, this screen gave " + got.width + " x " + got.height );
                return;
            }
            SwingUtilities.invokeAndWait( () -> {
                try {
                    mf[ 0 ].applyClustergramPreset();
                    final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                    tp.setMatrixColumnOrder( MatrixColumnOrder.Mode.CLUSTERED );
                    final int clades = tp.setCladeBands( "family", TreePanel.CLADE_VIS.BOXES );
                    tp.setColorByPropertyRef( "meta:source" );
                    mf[ 0 ].getMainPanel().getControlPanel().showWhole();
                    final Rectangle shared = legendAfterPaint( mf[ 0 ], tp, true );
                    final Rectangle rank = tp.getRankLegendBoundsForTest() == null ? null
                            : new Rectangle( tp.getRankLegendBoundsForTest() );
                    final Rectangle room = tp.roomAboveTreeForTest();
                    if ( ( clades < 2 ) || ( shared == null ) || ( rank == null ) || ( room == null )
                            || ( room.height < ( shared.height + rank.height + 30 ) ) ) {
                        fail( ok, "fixture: family boxes (" + clades + " clades), the Color-by legend " + shared
                                + " and the boxes' legend " + rank + ", and a room above the tree tall enough for both: "
                                + room );
                        return;
                    }
                    if ( !room.contains( shared ) || !room.contains( rank ) ) {
                        fail( ok, "both legends go to the room above the tree " + room + ", got " + shared + " and " + rank );
                    }
                    final Rectangle kept_clear = new Rectangle( shared );
                    kept_clear.grow( 10, 10 );
                    if ( kept_clear.intersects( rank ) ) {
                        fail( ok, "the boxes' legend " + rank + " stacks below the Color-by legend " + shared
                                + " with the gap kept, not on it" );
                    }
                }
                catch ( final Throwable t ) {
                    fail( ok, "unexpected: " + t );
                    t.printStackTrace();
                }
            } );
        }
        catch ( final Throwable e ) {
            fail( ok, "unexpected: " + e );
            e.printStackTrace();
        }
        finally {
            if ( mf[ 0 ] != null ) {
                try {
                    SwingUtilities.invokeAndWait( () -> mf[ 0 ].dispose() );
                }
                catch ( final Exception ignored ) {
                    // disposing a frame that never came up is not a test failure
                }
            }
        }
    }

    private static void roomAboveTreeIn( final boolean[] ok, final int w, final int h, final boolean narrow ) {
        final MainFrame[] mf = new MainFrame[ 1 ];
        try {
            final Phylogeny phy = demo();
            SwingUtilities.invokeAndWait( () -> {
                mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration(),
                                                               "room above the tree" );
                mf[ 0 ]._window.setLocation( -32000, -32000 );
            } );
            final java.awt.Dimension got = TestWindows.settle( mf[ 0 ]._window, w, h );
            if ( !got.equals( new java.awt.Dimension( w, h ) ) ) {
                System.out.println( "  [LegendColumnTest] NOT CHECKED: the room above the tree is measured in a " + w
                        + " x " + h + " window, this screen gave " + got.width + " x " + got.height );
                return;
            }
            SwingUtilities.invokeAndWait( () -> {
                try {
                    if ( narrow ) {
                        tooWideForTheRoom( ok, mf[ 0 ] );
                    }
                    else {
                        roomAboveTreeChecks( ok, mf[ 0 ] );
                    }
                }
                catch ( final Throwable t ) {
                    fail( ok, "unexpected: " + t );
                    t.printStackTrace();
                }
            } );
        }
        catch ( final Throwable e ) {
            fail( ok, "unexpected: " + e );
            e.printStackTrace();
        }
        finally {
            if ( mf[ 0 ] != null ) {
                try {
                    SwingUtilities.invokeAndWait( () -> mf[ 0 ].dispose() );
                }
                catch ( final Exception ignored ) {
                    // disposing a frame that never came up is not a test failure
                }
            }
        }
    }

    /** A clustergram's matrix tips: the demo's own tips, each given {@code ref} = one of {@code values} in turn. */
    private static void addField( final TreePanel tp, final String ref, final String[] values ) {
        int i = 0;
        for( final org.forester.phylogeny.PhylogenyNode t : tp.getPhylogeny().getExternalNodes() ) {
            t.getNodeData().getProperties()
                    .addProperty( new org.forester.phylogeny.data.Property( ref, values[ i++ % values.length ], "",
                                                                            "xsd:string",
                                                                            org.forester.phylogeny.data.Property.AppliesTo.NODE ) );
        }
    }

    /**
     * TOO WIDE. Legend text is capped, so at the program's own 900 px no legend is wider than the strip above the tree
     * (402 px there; the tree is at its least share already, so the slider does not narrow it). In a 640 px window the
     * strip is 214 x 70: a ONE-row legend whose value is a long phrase is wider than that and not taller, and keeps
     * the corner; the neighbour, a one-row legend with a short value, goes to the strip -- so the width is what
     * decided. (The column is given up for both: either would take more than 40% of that width.)
     */
    private static void tooWideForTheRoom( final boolean[] ok, final MainFrame mf ) {
        mf.applyClustergramPreset();
        final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
        tp.setMatrixColumnOrder( MatrixColumnOrder.Mode.CLUSTERED );
        mf.getMainPanel().getControlPanel().showWhole();
        addField( tp, "meta:k", new String[] { "yes" } );
        tp.setColorByPropertyRef( "meta:k" );
        final Rectangle fits = legendAfterPaint( mf, tp, true );
        final Rectangle fits_room = tp.roomAboveTreeForTest();
        if ( ( fits == null ) || ( fits_room == null ) || !fits_room.contains( fits ) ) {
            fail( ok, "640 px: a one-row legend with a short value goes to the room above the tree, got " + fits + " in "
                    + fits_room );
        }
        addField( tp, "meta:origin",
                  new String[] { "a hospital ward on the third floor of the old building, east wing" } );
        tp.setColorByPropertyRef( "meta:origin" );
        final Rectangle wide = legendAfterPaint( mf, tp, true );
        final Rectangle wide_room = tp.roomAboveTreeForTest();
        if ( ( wide == null ) || ( wide_room == null ) || ( ( wide.width + 10 ) <= wide_room.width )
                || ( ( wide.height + 10 ) > wide_room.height ) ) {
            fail( ok, "fixture: at 640 px a one-row legend with a long value is wider than the room above the tree but"
                    + " not taller, got " + wide + " in " + wide_room );
        }
        else if ( !atTopRightCorner( tp, wide ) ) {
            fail( ok, "a legend too wide for the room above the tree keeps its corner at the top right, got " + wide );
        }
    }

    private static void roomAboveTreeChecks( final boolean[] ok, final MainFrame mf ) {
        mf.applyClustergramPreset();
        final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
        final ControlPanel cp = mf.getMainPanel().getControlPanel();
        tp.setMatrixColumnOrder( MatrixColumnOrder.Mode.CLUSTERED ); // the dendrogram over the columns
        cp.showWhole();
        final Rectangle legend = legendAfterPaint( mf, tp, true );
        final Rectangle band = tp.matrixDendrogramBandForTest();
        final Rectangle room = tp.roomAboveTreeForTest();
        if ( ( legend == null ) || ( band == null ) ) {
            fail( ok, "fixture: the clustered clustergram draws a Color-by legend and a column dendrogram, got " + legend
                    + " / " + band );
            return;
        }
        if ( ( tp.legendColumnReserve() != 0 ) || ( room == null ) ) {
            fail( ok, "fixture: at 900 x 900 the column is given up and the strip above the tree is free, got a column of "
                    + tp.legendColumnReserve() + " and the room " + room );
            return;
        }
        // the headers and the dendrogram: right of the first column's leading edge, above the first row
        final int first_column_x = tp.annotationColumnSlotPointForTest( 0 ).x;
        final Rectangle headers = new Rectangle( first_column_x, 0, tp.getWidth() - first_column_x,
                                                 band.y + band.height + tp.annotationHeaderTopReserveForTest() );
        final int bg = tp.getTreeColorSet().getBackgroundColor().getRGB();
        final BufferedImage with = render( tp );
        final BufferedImage with_export = exportRender( tp );
        // the reference: the same layout, the legend dragged to the bottom-left corner (a dragged legend asks for no
        // column, and none is given here anyway, so nothing else moves)
        final Rectangle view = tp.getVisibleRect();
        tp.setLegendOffsetForTest( new Point( 0, view.height - legend.height ) );
        final BufferedImage without = render( tp );
        final BufferedImage without_export = exportRender( tp );
        final Rectangle moved = tp.getPropertyLegendBounds() == null ? null : new Rectangle( tp.getPropertyLegendBounds() );
        tp.setLegendOffsetForTest( null );
        if ( ( moved == null ) || moved.intersects( legend ) || moved.intersects( headers ) ) {
            fail( ok, "fixture: the reference legend must stand clear of both regions compared, got " + moved );
            return;
        }
        if ( inkIn( with, legend, bg ) < 50 ) {
            fail( ok, "fixture: the legend " + legend + " draws (nearly) nothing" );
        }
        if ( differing( with, without, headers ) != 0 ) {
            fail( ok, "the legend " + legend + " must leave the column headers and the dendrogram " + headers + " alone: "
                    + differing( with, without, headers ) + " pixels differ from the picture without it" );
        }
        if ( differing( with_export, without_export, headers ) != 0 ) {
            fail( ok, "...in an export too: " + differing( with_export, without_export, headers ) + " pixels differ" );
        }
        if ( inkIn( without, legend, bg ) != 0 ) {
            fail( ok, "the legend " + legend + " stands on " + inkIn( without, legend, bg )
                    + " pixels of the figure (counted in the picture without it)" );
        }
        if ( inkIn( without_export, legend, java.awt.Color.WHITE.getRGB() ) != 0 ) {
            fail( ok, "...in an export too: " + inkIn( without_export, legend, java.awt.Color.WHITE.getRGB() ) + " pixels" );
        }
        if ( inkIn( without, room, bg ) != 0 ) {
            fail( ok, "the room above the tree " + room + " must be EMPTY in the picture without the legend, it holds "
                    + inkIn( without, room, bg ) + " pixels of ink" );
        }
        // BIG MARKS on the first row, one kind at a time, each reaching past what the font and the gap allow for: the
        // room ends above every one of them and holds no ink
        final short saved_node = tp.getOptions().getDefaultNodeShapeSize();
        tp.getOptions().setDefaultNodeShapeSize( ( short ) 30 );
        tp.setSizeByPropertyRef( "meta:rpoB" ); // up to three times the base dot
        roomStaysEmpty( ok, mf, tp, "Size by's dots", first_column_x, bg );
        tp.setSizeByPropertyRef( null );
        for( final org.forester.phylogeny.PhylogenyNode t : tp.getPhylogeny().getExternalNodes() ) {
            t.getNodeData().getProperties().addProperty( new org.forester.phylogeny.data.Property( "beast:region",
                    t.getName().startsWith( "Kpn" ) ? "north" : "south", "", "xsd:string",
                    org.forester.phylogeny.data.Property.AppliesTo.NODE ) );
        }
        tp.setAncestralPieTrait( "region" ); // a tip's observed state: a whole pie, at the automatic size
        roomStaysEmpty( ok, mf, tp, "ancestral-state pies", first_column_x, bg );
        tp.setAncestralPieTrait( null );
        final String colored = tp.getColorByPropertyRef();
        tp.setColorByPropertyRef( null ); // no dot: the heat map's legend asks for the column, the tips show their shapes
        tp.getOptions().setDefaultNodeShapeSize( ( short ) 60 );
        mf._show_default_node_shapes_external_cbmi.doClick();
        roomStaysEmpty( ok, mf, tp, "large tip node shapes", first_column_x, bg );
        mf._show_default_node_shapes_external_cbmi.doClick();
        tp.setColorByPropertyRef( colored );
        tp.getOptions().setDefaultNodeShapeSize( saved_node );
        legendAfterPaint( mf, tp, true );
        // TOO TALL: fifteen categories, named long enough that the legend is as wide as the one above (or the column
        // would not be given up for it); it keeps the corner
        final String[] groups = new String[ 15 ];
        for( int k = 0; k < groups.length; ++k ) {
            groups[ k ] = "environmental sample group " + ( 10 + k );
        }
        addField( tp, "meta:group", groups );
        final String gyr = tp.getColorByPropertyRef();
        tp.setColorByPropertyRef( "meta:group" );
        final Rectangle tall = legendAfterPaint( mf, tp, true );
        final Rectangle tall_room = tp.roomAboveTreeForTest();
        if ( ( tall == null ) || ( tall_room == null ) || ( tall.height <= tall_room.height )
                || ( tall.width + 10 > tall_room.width ) ) {
            fail( ok, "fixture: a fifteen-category legend is taller than the room above the tree but not wider, got "
                    + tall + " in " + tall_room );
        }
        else if ( !atTopRightCorner( tp, tall ) ) {
            fail( ok, "a legend too tall for the room above the tree keeps its corner at the top right, got " + tall );
        }
        tp.setColorByPropertyRef( gyr );
        // THE OVERVIEW stands in the room (upper left by default) once the tree is zoomed past the view: the legend
        // keeps its corner. Its own neighbour first: the same zoom with the overview off does use the room.
        for( int z = 0; z < 4; ++z ) {
            cp.zoomInScreenX( AptxConstants.BUTTON_ZOOM_IN_FACTOR, AptxConstants.BUTTON_ZOOM_IN_X_CORRECTION_FACTOR );
        }
        tp.updateOvSizes();
        final boolean saved_ov = tp.getOptions().isShowOverview();
        tp.getOptions().setShowOverview( false );
        legendAfterPaint( mf, tp, true );
        final Rectangle no_ov_room = tp.roomAboveTreeForTest();
        tp.getOptions().setShowOverview( true );
        final Rectangle ov_legend = legendAfterPaint( mf, tp, true );
        if ( !tp.isOvOn() || ( no_ov_room == null ) ) {
            fail( ok, "fixture: zoomed in depth, the overview is on (" + tp.isOvOn() + ") and, with it hidden, the strip"
                    + " above the tree is still in view (" + no_ov_room + ")" );
        }
        else if ( ( tp.roomAboveTreeForTest() != null ) || ( ov_legend == null ) || !atTopRightCorner( tp, ov_legend ) ) {
            fail( ok, "with the overview in the strip above the tree the legend keeps its corner, got " + ov_legend
                    + " (room " + tp.roomAboveTreeForTest() + ")" );
        }
        tp.getOptions().setShowOverview( saved_ov );
        cp.showWhole();
        // THE OTHER FOUR LAYOUTS have no legend column, so nothing is given up and there is no strip: the legend
        // keeps its corner in each (named one by one: a guard that forgot one would pass a loop over "the radial ones")
        for( final String layout : new String[] { "circular", "unrooted", "root at top", "root at bottom" } ) {
            if ( layout.equals( "circular" ) ) {
                mf.typeChanged( mf._circular_type_cbmi );
            }
            else if ( layout.equals( "unrooted" ) ) {
                mf.typeChanged( mf._unrooted_type_cbmi );
            }
            else {
                mf.typeChanged( mf._rectangular_type_cbmi );
                tp.setTreeOrientation( layout.equals( "root at top" ) ? Options.TREE_ORIENTATION.ROOT_TOP
                        : Options.TREE_ORIENTATION.ROOT_BOTTOM );
            }
            cp.showWhole();
            final Rectangle l = legendAfterPaint( mf, tp, true );
            if ( ( tp.roomAboveTreeForTest() != null ) || ( l == null ) || !atTopRightCorner( tp, l ) ) {
                fail( ok, layout + ": no strip above the tree and the legend at its corner, got " + l + " (room "
                        + tp.roomAboveTreeForTest() + ")" );
            }
        }
        tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_LEFT );
        mf.typeChanged( mf._rectangular_type_cbmi );
        cp.showWhole();
        // THE SETTING OFF: the user's choice, the legend floats at its corner as it always did
        final Rectangle off = legendAfterPaint( mf, tp, false );
        if ( ( tp.roomAboveTreeForTest() != null ) || ( off == null ) || !atTopRightCorner( tp, off ) ) {
            fail( ok, "with Legend in Its Own Column off the legend stays at its corner, got " + off + " (room "
                    + tp.roomAboveTreeForTest() + ")" );
        }
        legendAfterPaint( mf, tp, true );
    }

    /**
     * With {@code what} on the first row, the room above the tree holds no ink: in the picture with the shared legend
     * dragged to the bottom-left corner. The precondition is that the mark really reaches 26 to 34 px above the first
     * tip -- higher than the tip-label font and the gap allow for -- so the room had to end above it.
     */
    private static void roomStaysEmpty( final boolean[] ok, final MainFrame mf, final TreePanel tp, final String what,
                                        final int first_column_x, final int bg ) {
        final Rectangle legend = legendAfterPaint( mf, tp, true );
        final Rectangle room = tp.roomAboveTreeForTest();
        final Rectangle view = tp.getVisibleRect();
        tp.setLegendOffsetForTest( new Point( 0, view.height - ( ( legend == null ) ? 100 : legend.height ) ) );
        final BufferedImage img = render( tp );
        tp.setLegendOffsetForTest( null );
        final Rectangle high = new Rectangle( 0, ( int ) firstTipY( tp ) - 34, first_column_x, 8 );
        if ( ( room == null ) || ( inkIn( img, high, bg ) < 20 ) ) {
            fail( ok, "fixture: " + what + ": a room above the tree (" + room + ") and the first row's mark reaching into "
                    + high + " (" + inkIn( img, high, bg ) + " px)" );
        }
        else if ( inkIn( img, room, bg ) != 0 ) {
            fail( ok, "with " + what + " the room above the tree " + room + " holds " + inkIn( img, room, bg )
                    + " pixels of the first row" );
        }
    }

    private static float firstTipY( final TreePanel tp ) {
        float min = Float.MAX_VALUE;
        for( final org.forester.phylogeny.PhylogenyNode t : tp.getPhylogeny().getExternalNodes() ) {
            min = Math.min( min, t.getYcoord() );
        }
        return min;
    }

    /** Whether {@code r} stands at the view's top-right corner, where every top-right legend's default is. */
    private static boolean atTopRightCorner( final TreePanel tp, final Rectangle r ) {
        final Rectangle view = tp.getVisibleRect();
        return ( Math.abs( ( r.x + r.width ) - ( ( view.x + view.width ) - 10 ) ) <= 2 ) && ( Math.abs( r.y - ( view.y + 10 ) ) <= 2 );
    }

    private static BufferedImage render( final TreePanel tp ) {
        tp.validate();
        final BufferedImage img = new BufferedImage( Math.max( tp.getWidth(), 100 ), Math.max( tp.getHeight(), 100 ),
                                                     BufferedImage.TYPE_INT_RGB );
        tp.printAll( img.getGraphics() );
        return img;
    }

    /** The same panel through the EXPORT path, at its own size. */
    private static BufferedImage exportRender( final TreePanel tp ) {
        final BufferedImage img = new BufferedImage( Math.max( tp.getWidth(), 100 ), Math.max( tp.getHeight(), 100 ),
                                                     BufferedImage.TYPE_INT_RGB );
        final java.awt.Graphics2D g = img.createGraphics();
        g.setColor( java.awt.Color.WHITE );
        g.fillRect( 0, 0, img.getWidth(), img.getHeight() );
        tp.paintPhylogeny( g, false, true, img.getWidth(), img.getHeight(), 0, 0 );
        g.dispose();
        return img;
    }

    private static int inkIn( final BufferedImage img, final Rectangle r, final int bg ) {
        int n = 0;
        for( int x = Math.max( 0, r.x ); x < Math.min( img.getWidth(), r.x + r.width ); ++x ) {
            for( int y = Math.max( 0, r.y ); y < Math.min( img.getHeight(), r.y + r.height ); ++y ) {
                if ( img.getRGB( x, y ) != bg ) {
                    ++n;
                }
            }
        }
        return n;
    }

    private static int differing( final BufferedImage a, final BufferedImage b, final Rectangle r ) {
        int n = 0;
        for( int x = Math.max( 0, r.x ); x < Math.min( a.getWidth(), r.x + r.width ); ++x ) {
            for( int y = Math.max( 0, r.y ); y < Math.min( a.getHeight(), r.y + r.height ); ++y ) {
                if ( a.getRGB( x, y ) != b.getRGB( x, y ) ) {
                    ++n;
                }
            }
        }
        return n;
    }

    /**
     * The protein-domain legend and the internal-taxonomy key stand at the right edge too (bottom right), and the
     * column is as wide as either: each gets a column while it is shown at its default spot and no other legend is,
     * and none once it is not shown. They were not counted, and covered the domain track beside them.
     */
    private static boolean bottomRightLegendsCount() {
        final boolean[] ok = { true };
        final File dir = new File( System.getProperty( "user.dir" ), "forester/demo" );
        for( final String name : new String[] { "domain-architectures.xml", "internal-taxa-check.xml" } ) {
            final boolean domains = name.startsWith( "domain" );
            final MainFrame[] mf = new MainFrame[ 1 ];
            try {
                final Phylogeny phy = FigureRenderer.readTrees( new File( dir, name ) )[ 0 ];
                SwingUtilities.invokeAndWait( () -> {
                    mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration(), name );
                    mf[ 0 ]._window.setLocation( -32000, -32000 );
                    mf[ 0 ]._window.setSize( 1200, 800 );
                    mf[ 0 ]._window.setVisible( true );
                } );
                TestWindows.settle( mf[ 0 ]._window, 1200, 800 ); // never the stale 900 x 900 (TestWindows says why)
                SwingUtilities.invokeAndWait( () -> {
                    final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                    final ControlPanel cp = mf[ 0 ].getMainPanel().getControlPanel();
                    tp.setPhylogenyGraphicsType( Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
                    cp.demoSelectColorByProperty( null ); // no colour legend: the column, if any, is this legend's
                    tp.setColorByPropertyRef( null );
                    if ( domains ) {
                        cp.setCheckbox( DisplayOption.SHOW_DOMAIN_ARCHITECTURES, true );
                    }
                    cp.showWhole();
                    tp.printAll( new BufferedImage( Math.max( tp.getWidth(), 100 ), Math.max( tp.getHeight(), 100 ),
                                                    BufferedImage.TYPE_INT_RGB ).getGraphics() );
                    if ( tp.legendColumnReserve() != 0 ) {
                        fail( ok, name + ": precondition: without a legend shown nothing is reserved, got "
                                + tp.legendColumnReserve() );
                    }
                    if ( domains ) {
                        tp.getOptions().setDomainLabelMode( Options.DOMAIN_LABEL_MODE.LEGEND );
                    }
                    else {
                        tp.getOptions().setShowInternalTaxonomyKey( true );
                    }
                    cp.showWhole();
                    tp.printAll( new BufferedImage( Math.max( tp.getWidth(), 100 ), Math.max( tp.getHeight(), 100 ),
                                                    BufferedImage.TYPE_INT_RGB ).getGraphics() );
                    final Rectangle box = domains ? tp.domainLegendBoundsForTest() : tp.internalTaxaKeyBoundsForTest();
                    if ( box == null ) {
                        fail( ok, name + ": precondition: the " + ( domains ? "domain legend" : "internal-taxonomy key" )
                                + " is drawn" );
                        return;
                    }
                    if ( tp.legendColumnReserve() < box.width ) {
                        fail( ok, name + ": the " + ( domains ? "domain legend" : "internal-taxonomy key" ) + " (" + box.width
                                + " px wide) must get a column at the right, reserve was " + tp.legendColumnReserve() );
                    }
                    if ( ( box.x + box.width ) < ( tp.getVisibleRect().width - 40 ) ) {
                        fail( ok, name + ": precondition: it stands at the right edge, box " + box + " in a view "
                                + tp.getVisibleRect().width + " px wide" );
                    }
                } );
            }
            catch ( final Throwable e ) {
                e.printStackTrace();
                ok[ 0 ] = false;
            }
            finally {
                if ( mf[ 0 ] != null ) {
                    try {
                        SwingUtilities.invokeAndWait( () -> mf[ 0 ].dispose() );
                    }
                    catch ( final Exception ignored ) {
                        // disposing a frame that never came up is not a test failure
                    }
                }
            }
        }
        return ok[ 0 ];
    }

    private static boolean fail( final boolean[] ok, final String msg ) {
        System.out.println( "  [LegendColumnTest] " + msg );
        ok[ 0 ] = false;
        return false;
    }

    /** The demo tree with its table joined on, as File &gt; Demo Trees leaves it. */
    private static Phylogeny demo() throws Exception {
        final File dir = new File( System.getProperty( "user.dir" ), "forester/demo" );
        final Phylogeny phy = FigureRenderer.readTrees( new File( dir, "sparse-accessory-genome.xml" ) )[ 0 ];
        final NodeDataImporter.Table table = NodeDataImporter
                .parseTable( Files.readString( new File( dir, "sparse-accessory-genome.tsv" ).toPath() ) );
        NodeDataImporter.apply( phy, table, table.defaultKeyColumn(), NodeDataImporter.MatchBy.TIP_NAME );
        return phy;
    }

    private static boolean legendColumnOk() {
        final boolean[] ok = { true };
        final MainFrame[] mf = new MainFrame[ 1 ];
        try {
            final Phylogeny phy = demo();
            SwingUtilities.invokeAndWait( () -> {
                mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration(),
                                                               "legend column" );
                mf[ 0 ]._window.setLocation( -32000, -32000 );
                mf[ 0 ]._window.setSize( 1200, 800 );
                mf[ 0 ]._window.setVisible( true );
            } );
            // Measured at 1200 x 800, never at the 900 x 900 the window was created at (TestWindows says why): in the
            // 720 px panel of that window the column would leave the tree no room, so it is given up by design.
            TestWindows.settle( mf[ 0 ]._window, 1200, 800 );
            SwingUtilities.invokeAndWait( () -> {
                try {
                    mf[ 0 ].applyClustergramPreset(); // rectangular, root on the left, the matrix at the right
                    final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                    mf[ 0 ].getMainPanel().getControlPanel().showWhole(); // one fit to start from; the clicks re-fit
                    final int columns = MatrixColumnOrder.matrixRefs( tp.getAnnotationColumnSpecs() ).size();
                    if ( columns != 18 ) {
                        fail( ok, "the fixture should give 18 matrix columns, got " + columns );
                        return;
                    }
                    // ON by default: the window agrees with the figure unless the user says otherwise
                    if ( !mf[ 0 ].getOptions().isReserveLegendColumn() ) {
                        fail( ok, "the setting must be ON by default" );
                    }
                    if ( !Options.createDefaultInstance().isReserveLegendColumn() ) {
                        fail( ok, "a fresh Options must default to ON (what Reset to Defaults restores)" );
                    }
                    // the backing menu item drives Options, and applyOptionsToMenuStates is its inverse
                    mf[ 0 ]._legend_column_cbmi.doClick();
                    if ( mf[ 0 ].getOptions().isReserveLegendColumn() ) {
                        fail( ok, "clicking the backing menu item must write the setting through to Options" );
                    }
                    // ...and the inverse must CORRECT an item that is out of step. Putting it back from where the
                    // click already left it would pass even if applyOptionsToMenuStates ignored this item entirely,
                    // so drive the item (not Options: setSelected fires no action) the WRONG way first.
                    mf[ 0 ]._legend_column_cbmi.setSelected( true );
                    mf[ 0 ].applyOptionsToMenuStates( mf[ 0 ].getOptions() );
                    if ( mf[ 0 ]._legend_column_cbmi.isSelected() ) {
                        fail( ok, "applyOptionsToMenuStates must put the menu item back where Options says" );
                    }
                    final Rectangle off_legend = legendAfterPaint( mf[ 0 ], tp, false );
                    final Point off_header = tp.annotationColumnGrabPointForTest( columns - 1 );
                    final int off_reserve = tp.legendColumnReserve();
                    final Rectangle on_legend = legendAfterPaint( mf[ 0 ], tp, true );
                    final Point on_header = tp.annotationColumnGrabPointForTest( columns - 1 );
                    final int on_reserve = tp.legendColumnReserve();
                    if ( ( off_legend == null ) || ( on_legend == null ) ) {
                        fail( ok, "a clustergram always draws the shared matrix legend; got " + off_legend + " / "
                                + on_legend );
                        return;
                    }
                    if ( ( off_header == null ) || ( on_header == null ) ) {
                        fail( ok, "the last column must have a header to hit-test; got " + off_header + " / "
                                + on_header );
                        return;
                    }
                    // the header band: the strip above the first tip that the rotated column names are drawn in,
                    // its height straight from the layout (annotationHeaderTopReserve), at the last column's x
                    final int band = tp.annotationHeaderTopReserveForTest();
                    if ( band <= 0 ) {
                        fail( ok, "the clustergram must reserve a band for its column headers, got " + band );
                        return;
                    }
                    final Rectangle off_band = new Rectangle( off_header.x, 0, 1, band );
                    final Rectangle on_band = new Rectangle( on_header.x, 0, 1, band );
                    // OFF: the bug. Assert it, or the ON case below proves nothing.
                    if ( off_reserve != 0 ) {
                        fail( ok, "with the setting OFF nothing may be reserved, got " + off_reserve );
                    }
                    if ( !off_legend.intersects( off_band ) ) {
                        fail( ok, "fixture: with the setting OFF the legend " + off_legend + " must cover the last"
                                + " column's header band " + off_band + " -- if it no longer does, this test stopped"
                                + " measuring the thing the setting fixes" );
                    }
                    // ON: the same header, clear of the legend, in a column of its own
                    if ( on_reserve <= 0 ) {
                        fail( ok, "with the setting ON the legend must get a column, reserve was " + on_reserve
                                + " (in a panel " + tp.getWidth() + " px wide; where the column would leave the tree"
                                + " no room it is given up by design)" );
                    }
                    if ( on_legend.intersects( on_band ) ) {
                        fail( ok, "with the setting ON the legend " + on_legend + " still covers the last column's"
                                + " header band " + on_band );
                    }
                    if ( on_header.x >= on_legend.x ) {
                        fail( ok, "the last column must end left of the legend box: header x=" + on_header.x
                                + ", legend starts at x=" + on_legend.x );
                    }
                    // the column is what moved it: the header sits further left than it did with the setting off
                    if ( on_header.x >= off_header.x ) {
                        fail( ok, "reserving the column must pull the matrix left: header x went from " + off_header.x
                                + " to " + on_header.x );
                    }
                    // THE COLUMN NEVER COSTS THE TREE ITS ROOM. Laid out for narrower and narrower pages (as a
                    // fixed-size export does), the 18 matrix columns and the legend column together come to exceed
                    // the page; the budget honours every minimum and gives the tree what is left, which was NOTHING
                    // (every tip in one column at the left edge, no branch drawn). The column is given up before
                    // that: at every width the tree keeps a good part of the page, and at the widths where the column
                    // would have left it none, there is no column.
                    int kept = 0, given_up = 0, narrowest_tree = Integer.MAX_VALUE, at = 0;
                    // (down to 380 px: under that the matrix and the labels alone leave the tree less, column or none)
                    for( int w = 900; w >= 380; w -= 20 ) {
                        final int[] token = tp.layoutForExportSize( w, 600 );
                        try {
                            final int reserve = tp.legendColumnReserve();
                            final int tree = tp.grantedTreeWidthForTest();
                            if ( reserve > 0 ) {
                                ++kept;
                            }
                            else {
                                ++given_up;
                            }
                            if ( ( ( 100 * tree ) / w ) < ( ( 100 * narrowest_tree ) / Math.max( 1, at ) ) || ( at == 0 ) ) {
                                narrowest_tree = tree;
                                at = w;
                            }
                            if ( tree < ( w / 8 ) ) {
                                fail( ok, "laid out " + w + " px wide, the tree must keep room beside the matrix and the "
                                        + "legend column: it got " + tree + " px (legend column " + reserve + ")" );
                            }
                        }
                        finally {
                            tp.restoreLayoutAfterExport( token );
                        }
                    }
                    if ( ( kept < 3 ) || ( given_up < 3 ) ) {
                        fail( ok, "precondition: between 900 and 380 px the legend column is kept at the wide end and given"
                                + " up at the narrow end: kept at " + kept + " widths, given up at " + given_up
                                + " (the tree's smallest part of the page: " + narrowest_tree + " of " + at + " px)" );
                    }
                }
                catch ( final Throwable t ) {
                    fail( ok, "unexpected: " + t );
                    t.printStackTrace();
                }
            } );
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
        finally {
            if ( mf[ 0 ] != null ) {
                try {
                    SwingUtilities.invokeAndWait( () -> mf[ 0 ].dispose() );
                }
                catch ( final Exception ignored ) {
                    // disposing a frame that never came up is not a test failure
                }
            }
        }
        return ok[ 0 ];
    }

    /**
     * Puts the setting where {@code reserve} wants it THROUGH THE UI -- a click on the backing menu item, the same
     * event the Settings checkbox sends -- and paints. Nothing here re-fits the tree: the click's own handler has to,
     * or the new reserve would not reach the layout. The legend bounds this test reads are recorded by the paint, so
     * a measurement taken without one would be the previous layout's.
     */
    private static Rectangle legendAfterPaint( final MainFrame mf, final TreePanel tp, final boolean reserve ) {
        if ( mf.getOptions().isReserveLegendColumn() != reserve ) {
            mf._legend_column_cbmi.doClick();
        }
        tp.validate();
        final BufferedImage img = new BufferedImage( Math.max( tp.getWidth(), 100 ), Math.max( tp.getHeight(), 100 ),
                                                     BufferedImage.TYPE_INT_RGB );
        tp.printAll( img.getGraphics() );
        img.flush();
        final Rectangle r = tp.getPropertyLegendBounds();
        return ( r == null ) ? null : new Rectangle( r ); // a copy: the next paint overwrites the panel's own
    }
}
