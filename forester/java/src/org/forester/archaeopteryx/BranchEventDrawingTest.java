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
import java.util.Arrays;
import java.util.List;
import java.util.Map;

import javax.swing.SwingUtilities;

import org.forester.archaeopteryx.Options.PHYLOGENY_GRAPHICS_TYPE;
import org.forester.archaeopteryx.Options.TREE_ORIENTATION;
import org.forester.io.parsers.nhx.NHXParser;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.data.Property.AppliesTo;
import org.forester.phylogeny.factories.ParserBasedPhylogenyFactory;

/**
 * The "Branch Events" display: what a branch shows ({@link BranchEventText}), the switch (offered and on where a
 * tree states events, a saved figure wins, Reset), the text drawn along the branch in all five layouts, what is
 * in its way, the hover card and the "Branch Events" search field.
 */
public final class BranchEventDrawingTest {

    private static final String     EV      = "aptx:branch_event";
    private static final String     DEMO    = "forester/demo/branch-events.xml";
    private static final String     TWIN    = "forester/demo/branch-events-none.xml";
    private static final Object[][] LAYOUTS = {
            { "root at the left", PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR, TREE_ORIENTATION.ROOT_LEFT },
            { "root at the top", PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR, TREE_ORIENTATION.ROOT_TOP },
            { "root at the bottom", PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR, TREE_ORIENTATION.ROOT_BOTTOM },
            { "circular", PHYLOGENY_GRAPHICS_TYPE.CIRCULAR, TREE_ORIENTATION.ROOT_LEFT },
            { "unrooted", PHYLOGENY_GRAPHICS_TYPE.UNROOTED, TREE_ORIENTATION.ROOT_LEFT } };

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( ok ? "BranchEventDrawing: OK." : "BranchEventDrawing: FAILED." );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        try {
            boolean ok = text() && hover() && search();
            if ( GraphicsEnvironment.isHeadless() ) {
                return ok;
            }
            ok &= theSwitch();
            ok &= fiveLayouts();
            ok &= inTheWay();
            ok &= supportInTheWay();
            ok &= afterTheWholeTree();
            ok &= resetInAView();
            ok &= verticalTipLabels();
            ok &= canvasEdge();
            ok &= radialOrder();
            ok &= verticalNames();
            return ok;
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
    }

    private static boolean ck( final boolean b, final String what ) {
        if ( !b ) {
            System.out.println( "BranchEventDrawingTest FAILED: " + what );
        }
        return b;
    }

    private static Phylogeny newick( final String nh ) throws Exception {
        return ParserBasedPhylogenyFactory.getInstance().create( nh, new NHXParser() )[ 0 ];
    }

    private static void add( final PhylogenyNode n, final String ref, final String value, final AppliesTo to ) {
        if ( n.getNodeData().getProperties() == null ) {
            n.getNodeData().setProperties( new PropertiesList() );
        }
        n.getNodeData().getProperties().addProperty( new Property( ref, value, "", "xsd:string", to ) );
    }

    private static void events( final PhylogenyNode n, final String... values ) {
        for( final String v : values ) {
            add( n, EV, v, AppliesTo.PARENT_BRANCH );
        }
    }

    // ---- what a branch shows ----------------------------------------------------------------------------------

    private static boolean text() throws Exception {
        boolean ok = true;
        final Phylogeny phy = newick( "((A:1,B:1)y:1,C:1)r" );
        final PhylogenyNode a = phy.getNode( "A" );
        ok &= ck( BranchEventText.eventsOf( a ).isEmpty() && BranchEventText.onBranch( a ).isEmpty()
                && BranchEventText.eventsOf( null ).isEmpty(), "a node without properties states no event" );
        add( a, EV, "S:NODE1X", AppliesTo.NODE ); // not about the branch
        add( a, EV, "   ", AppliesTo.PARENT_BRANCH ); // empty once trimmed
        add( a, "aptx:other", "S:OTHER1X", AppliesTo.PARENT_BRANCH ); // another ref
        add( a, "vipr:host", "Human", AppliesTo.NODE );
        ok &= ck( BranchEventText.eventsOf( a ).isEmpty() && BranchEventText.nodesWithEvents( phy ).isEmpty(),
                  "an event needs the ref, the parent branch and a value: " + BranchEventText.eventsOf( a ) );
        events( a, " S:D614G ", "S:N501Y", "nuc:A123G" );
        ok &= ck( BranchEventText.eventsOf( a ).equals( Arrays.asList( "S:D614G", "S:N501Y", "nuc:A123G" ) ),
                  "the events in the file's order, trimmed: " + BranchEventText.eventsOf( a ) );
        ok &= ck( "S:D614G, S:N501Y, nuc:A123G".equals( BranchEventText.onBranch( a ) ),
                  "three events are all shown: " + BranchEventText.onBranch( a ) );
        events( a, "e4" );
        ok &= ck( "S:D614G, S:N501Y, nuc:A123G, +1 more".equals( BranchEventText.onBranch( a ) ),
                  "a fourth is counted: " + BranchEventText.onBranch( a ) );
        events( a, "e5", "e6", "e7", "e8" );
        ok &= ck( "S:D614G, S:N501Y, nuc:A123G, +5 more".equals( BranchEventText.onBranch( a ) ),
                  "the first three, then how many more: " + BranchEventText.onBranch( a ) );
        ok &= ck( "S:D614G, +7 more".equals( BranchEventText.label( BranchEventText.eventsOf( a ), 1 ) )
                && "".equals( BranchEventText.label( null, 3 ) ), "label( events, shown )" );
        events( phy.getNode( "y" ), "nuc:C2T" );
        final List<PhylogenyNode> with = BranchEventText.nodesWithEvents( phy );
        ok &= ck( ( with.size() == 2 ) && ( with.get( 0 ) == phy.getNode( "y" ) ) && ( with.get( 1 ) == a ),
                  "the nodes with events, in preorder: " + with.size() );
        ok &= ck( ( BranchEventText.SHOWN_ON_BRANCH == 3 ) && ( BranchEventText.SHOWN_ON_HOVER == 10 ), "3 and 10" );
        return ok;
    }

    // ---- the hover card ---------------------------------------------------------------------------------------

    private static int headingAt( final List<NodeHoverText.Row> rows, final String heading ) {
        for( int i = 0; i < rows.size(); ++i ) {
            if ( rows.get( i ).isHeading() && heading.equals( rows.get( i ).key ) ) {
                return i;
            }
        }
        return -1;
    }

    private static boolean hover() throws Exception {
        boolean ok = true;
        final Phylogeny phy = newick( "((A:1,B:1)y:1,C:1)r" );
        ok &= ck( headingAt( NodeHoverText.rows( phy.getNode( "A" ) ), "Branch Events" ) < 0, "no events, no heading" );
        events( phy.getNode( "A" ), "S:D614G", "nuc:A1G" );
        List<NodeHoverText.Row> rows = NodeHoverText.rows( phy.getNode( "A" ) );
        int at = headingAt( rows, "Branch Events" );
        ok &= ck( ( at >= 0 ) && ( rows.size() == ( at + 3 ) ) && "S:D614G".equals( rows.get( at + 1 ).value )
                && "nuc:A1G".equals( rows.get( at + 2 ).value ) && ( headingAt( rows, "Metadata" ) < 0 ),
                  "the card lists a node's events under their own heading, and not as metadata: " + rows );
        final String[] twelve = new String[ 12 ];
        for( int i = 0; i < 12; ++i ) {
            twelve[ i ] = "nuc:A" + ( i + 1 ) + "G";
        }
        events( phy.getNode( "B" ), twelve );
        rows = NodeHoverText.rows( phy.getNode( "B" ) );
        at = headingAt( rows, "Branch Events" );
        ok &= ck( ( at >= 0 ) && ( rows.size() == ( at + 12 ) ) && "nuc:A1G".equals( rows.get( at + 1 ).value )
                && "nuc:A10G".equals( rows.get( at + 10 ).value ) && "+2 more".equals( rows.get( at + 11 ).value ),
                  "the first ten of twelve, then \"+2 more\": " + rows );
        return ok;
    }

    // ---- the search field -------------------------------------------------------------------------------------

    private static SearchField field( final Phylogeny phy, final String label ) {
        for( final SearchField f : SearchField.availableFields( phy ) ) {
            if ( label.equals( f.label() ) ) {
                return f;
            }
        }
        return null;
    }

    private static boolean search() throws Exception {
        boolean ok = true;
        final Phylogeny phy = newick( "((A:1,B:1)y:1,C:1)r" );
        add( phy.getNode( "C" ), "aptx:other", "hidden", AppliesTo.PARENT_BRANCH );
        add( phy.getNode( "C" ), EV, "S:NODE1X", AppliesTo.NODE );
        ok &= ck( field( phy, "Branch Events" ) == null, "a tree without events offers no Branch Events field" );
        events( phy.getNode( "A" ), " S:D614G ", "nuc:A1G" );
        final SearchField f = field( phy, "Branch Events" );
        ok &= ck( ( f != null ) && !f.isNumeric() && ( f.kind() == SearchField.Kind.BRANCH_EVENTS ),
                  "a tree with events offers the text field \"Branch Events\"" );
        final List<String> labels = new java.util.ArrayList<>();
        for( final SearchField x : SearchField.availableFields( phy ) ) {
            labels.add( x.label() );
        }
        ok &= ck( ( labels.indexOf( "Branch Events" ) > labels.indexOf( "Node Name" ) )
                && ( labels.indexOf( "Branch Events" ) < labels.indexOf( "Branch Length" ) ),
                  "it stands among the text fields, before the numeric ones: " + labels );
        if ( f == null ) {
            return false;
        }
        ok &= ck( f.stringValues( phy.getNode( "A" ) ).equals( Arrays.asList( "S:D614G", "nuc:A1G" ) )
                && f.stringValues( phy.getNode( "C" ) ).isEmpty() && f.stringValues( phy.getNode( "y" ) ).isEmpty(),
                  "its values are the node's events, one each" );
        ok &= ck( SearchField.distinctValues( phy, f ).equals( Arrays.asList( "nuc:A1G", "S:D614G" ) ),
                  "its suggestions: " + SearchField.distinctValues( phy, f ) );
        final SearchField any = SearchField.anyText();
        ok &= ck( any.stringValues( phy.getNode( "A" ) ).contains( "S:D614G" ), "Any Text reads the events" );
        ok &= ck( !any.stringValues( phy.getNode( "C" ) ).contains( "hidden" )
                && !any.stringValues( phy.getNode( "C" ) ).contains( "S:NODE1X" ),
                  "...and no other internal property: " + any.stringValues( phy.getNode( "C" ) ) );
        int labelled = 0;
        for( final SearchField x : SearchField.availableFields( phy ) ) {
            if ( x.label().startsWith( "aptx:" ) ) {
                ++labelled;
            }
        }
        ok &= ck( labelled == 0, "no aptx: ref is offered as a field of its own" );
        return ok;
    }

    // ---- the window -------------------------------------------------------------------------------------------

    private static MainFrame open( final Phylogeny phy ) throws Exception {
        final MainFrame[] mf = new MainFrame[ 1 ];
        SwingUtilities.invokeAndWait( () -> {
            mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] {}, new Configuration(), "branch events" );
            AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { phy }, "branch events", "", mf[ 0 ].getConfiguration(),
                                           mf[ 0 ].getMainPanel() );
            mf[ 0 ]._window.setSize( 1300, 850 );
            mf[ 0 ]._window.validate();
        } );
        return mf[ 0 ];
    }

    private static Phylogeny read( final String path ) throws Exception {
        return FigureRenderer.readTrees( new File( System.getProperty( "user.dir" ), path ) )[ 0 ];
    }

    private static BufferedImage paint( final MainFrame mf, final TreePanel tp ) {
        mf.showWhole();
        tp.paintImmediately( 0, 0, tp.getWidth(), tp.getHeight() );
        tp.recordBranchEventBoxesForTest( true );
        final BufferedImage img = new BufferedImage( tp.getWidth(), tp.getHeight(), BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = img.createGraphics();
        tp.printAll( g );
        g.dispose();
        return img;
    }

    private static int differing( final BufferedImage a, final BufferedImage b, final float[] box ) {
        int n = 0;
        final int x0 = Math.max( 0, ( int ) Math.floor( box[ 0 ] ) ), y0 = Math.max( 0, ( int ) Math.floor( box[ 1 ] ) );
        final int x1 = Math.min( a.getWidth(), ( int ) Math.ceil( box[ 0 ] + box[ 2 ] ) );
        final int y1 = Math.min( a.getHeight(), ( int ) Math.ceil( box[ 1 ] + box[ 3 ] ) );
        for( int y = y0; y < y1; ++y ) {
            for( int x = x0; x < x1; ++x ) {
                if ( a.getRGB( x, y ) != b.getRGB( x, y ) ) {
                    ++n;
                }
            }
        }
        return n;
    }

    /** Offered and on where the tree states events; a saved figure wins; Reset brings the default back. */
    private static boolean theSwitch() throws Exception {
        final boolean[] ok = { true };
        final MainFrame with = open( read( DEMO ) );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = with.getMainPanel().getCurrentTreePanel();
            final ControlPanel cp = with.getMainPanel().getControlPanel();
            ok[ 0 ] &= ck( cp.isCheckboxRowVisibleForTest( DisplayOption.SHOW_BRANCH_EVENTS )
                    && tp.shows( DisplayOption.SHOW_BRANCH_EVENTS ) && cp.isShowBranchEvents(),
                           "a tree with events opens with Branch Events offered and ticked" );
            cp.setCheckbox( DisplayOption.SHOW_BRANCH_EVENTS, false );
            ok[ 0 ] &= ck( !tp.shows( DisplayOption.SHOW_BRANCH_EVENTS ), "unticked, the tab shows none" );
            paint( with, tp );
            ok[ 0 ] &= ck( tp.branchEventBoxesForTest().isEmpty(), "...and none is drawn" );
            with.resetToDefaults();
            ok[ 0 ] &= ck( tp.shows( DisplayOption.SHOW_BRANCH_EVENTS ) && cp.isShowBranchEvents(),
                           "Reset to Defaults shows them again" );
            with.dispose();
        } );
        final MainFrame without = open( read( TWIN ) );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = without.getMainPanel().getCurrentTreePanel();
            final ControlPanel cp = without.getMainPanel().getControlPanel();
            ok[ 0 ] &= ck( !cp.isCheckboxRowVisibleForTest( DisplayOption.SHOW_BRANCH_EVENTS )
                    && !tp.shows( DisplayOption.SHOW_BRANCH_EVENTS ),
                           "the twin without events offers no Branch Events checkbox and shows none" );
            without.resetToDefaults();
            ok[ 0 ] &= ck( !tp.shows( DisplayOption.SHOW_BRANCH_EVENTS ), "...after Reset too" );
            without.dispose();
        } );
        final Phylogeny saved_off = read( DEMO );
        FigureSpec.writeToTree( saved_off, FigureSpec.parse( "v1;show.SHOW_BRANCH_EVENTS=false" ) );
        final MainFrame off = open( saved_off );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = off.getMainPanel().getCurrentTreePanel();
            ok[ 0 ] &= ck( off.getMainPanel().getControlPanel().isCheckboxRowVisibleForTest( DisplayOption.SHOW_BRANCH_EVENTS )
                    && !tp.shows( DisplayOption.SHOW_BRANCH_EVENTS ),
                           "a figure saved with Branch Events off opens with them off, the checkbox still offered" );
            final FigureSpec written = FigureSpec.capture( tp );
            ok[ 0 ] &= ck( Boolean.FALSE.equals( written.shows( DisplayOption.SHOW_BRANCH_EVENTS ) ),
                           "the figure remembers the switch" );
            off.dispose();
        } );
        return ok[ 0 ];
    }

    /** The demo's four branches with events, each drawn in every layout, with and without the lengths. */
    private static boolean fiveLayouts() throws Exception {
        final boolean[] ok = { true };
        final Phylogeny phy = read( DEMO );
        final int stating = BranchEventText.nodesWithEvents( phy ).size();
        ok[ 0 ] &= ck( stating == 4, "the demo states events on four branches: " + stating );
        final MainFrame mf = open( phy );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
            final ControlPanel cp = mf.getMainPanel().getControlPanel();
            for( final boolean lengths : new boolean[] { false, true } ) {
                cp.setCheckbox( DisplayOption.WRITE_BRANCH_LENGTH_VALUES, lengths );
                for( final Object[] layout : LAYOUTS ) {
                    final String in = " (" + layout[ 0 ] + ( lengths ? ", lengths shown)" : ")" );
                    tp.setPhylogenyGraphicsType( ( PHYLOGENY_GRAPHICS_TYPE ) layout[ 1 ] );
                    tp.setTreeOrientation( ( TREE_ORIENTATION ) layout[ 2 ] );
                    cp.setCheckbox( DisplayOption.SHOW_BRANCH_EVENTS, true );
                    final BufferedImage on = paint( mf, tp );
                    final Map<Long, float[]> boxes = tp.branchEventBoxesForTest();
                    final int refused = tp.branchEventsRefusedForTest();
                    cp.setCheckbox( DisplayOption.SHOW_BRANCH_EVENTS, false );
                    final BufferedImage off = paint( mf, tp );
                    ok[ 0 ] &= ck( tp.branchEventBoxesForTest().isEmpty(), "switched off, none is drawn" + in );
                    if ( lengths ) {
                        // no event is written across a length: the lengths' ink (the picture with lengths against
                        // the one without) and the events' ink (with events against without) share no pixel
                        cp.setCheckbox( DisplayOption.WRITE_BRANCH_LENGTH_VALUES, false );
                        final BufferedImage plain = paint( mf, tp );
                        cp.setCheckbox( DisplayOption.WRITE_BRANCH_LENGTH_VALUES, true );
                        int length_ink = 0, shared = 0;
                        for( int y = 0; y < on.getHeight(); ++y ) {
                            for( int x = 0; x < on.getWidth(); ++x ) {
                                if ( off.getRGB( x, y ) != plain.getRGB( x, y ) ) {
                                    ++length_ink;
                                    if ( on.getRGB( x, y ) != off.getRGB( x, y ) ) {
                                        ++shared;
                                    }
                                }
                            }
                        }
                        ok[ 0 ] &= ck( ( length_ink > 100 ) && ( shared == 0 ),
                                       "no event is written across a length" + in + ": " + shared + " of " + length_ink );
                    }
                    ok[ 0 ] &= ck( ( boxes.size() == 4 ) && ( refused == 0 ),
                                   "four events drawn, none left out" + in + ": " + boxes.size() + ", " + refused );
                    for( final PhylogenyNode n : BranchEventText.nodesWithEvents( phy ) ) {
                        final float[] box = boxes.get( Long.valueOf( n.getId() ) );
                        if ( !ck( box != null, "the events of " + n.getName() + " are drawn" + in ) ) {
                            ok[ 0 ] = false;
                            continue;
                        }
                        final int ink = differing( on, off, box );
                        ok[ 0 ] &= ck( ( box[ 0 ] >= 0 ) && ( box[ 1 ] >= 0 ) && ( ( box[ 0 ] + box[ 2 ] ) <= on.getWidth() )
                                && ( ( box[ 1 ] + box[ 3 ] ) <= on.getHeight() ), "inside the panel" + in );
                        ok[ 0 ] &= ck( ink >= 20, "ink where the events of " + n.getName() + " stand" + in + ": " + ink );
                    }
                    // nothing but the event texts differs between the two pictures: they take no room in the layout
                    int outside = 0;
                    for( int y = 0; y < on.getHeight(); ++y ) {
                        for( int x = 0; x < on.getWidth(); ++x ) {
                            if ( on.getRGB( x, y ) != off.getRGB( x, y ) ) {
                                boolean in_a_box = false;
                                for( final float[] b : boxes.values() ) {
                                    in_a_box |= ( x >= ( b[ 0 ] - 2 ) ) && ( x <= ( b[ 0 ] + b[ 2 ] + 2 ) ) && ( y >= ( b[ 1 ] - 2 ) )
                                            && ( y <= ( b[ 1 ] + b[ 3 ] + 2 ) );
                                }
                                if ( !in_a_box ) {
                                    ++outside;
                                }
                            }
                        }
                    }
                    ok[ 0 ] &= ck( outside == 0, "the switch changes nothing but the event texts" + in + ": " + outside );
                }
            }
            mf.dispose();
        } );
        return ok[ 0 ];
    }

    /**
     * A support value is in an event's way, in EVERY paint. Twenty groups hang from the root, each a supported
     * pair (a, b)Q beside a tip T whose long events, written above T's branch, reach under Q's branch where the
     * support value stands below it, a row and a half higher. The support values are placed first (tree order),
     * so no T's events are drawn -- in the first paint and in the paints after it, which remember the support
     * values' claims instead of making them again unless events are shown. Without the support values every T's
     * events are drawn.
     */
    private static boolean supportInTheWay() throws Exception {
        final boolean[] ok = { true };
        final StringBuilder nh = new StringBuilder( "(" );
        for( int i = 0; i < 20; ++i ) {
            nh.append( i > 0 ? "," : "" ).append( "(a" ).append( i ).append( ":0.05,b" ).append( i ).append( ":0.05)Q" ).append( i )
                    .append( ":1,T" ).append( i ).append( ":1.05" );
        }
        final Phylogeny phy = newick( nh.append( ")r" ).toString() );
        for( int i = 0; i < 20; ++i ) {
            phy.getNode( "Q" + i ).getBranchData()
                    .addConfidence( new org.forester.phylogeny.data.Confidence( 95, "bootstrap" ) );
            phy.getNode( "Q" + i ).setName( "" );
            events( phy.getNode( "T" + i ), "ORF1ab:a_long_event_number_one", "ORF1ab:a_long_event_number_two",
                    "ORF1ab:a_long_event_number_three", "nuc:A1G" );
        }
        final MainFrame mf = open( phy );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
            final ControlPanel cp = mf.getMainPanel().getControlPanel();
            tp.setPhylogenyGraphicsType( PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
            tp.setTreeOrientation( TREE_ORIENTATION.ROOT_LEFT );
            cp.setCheckbox( DisplayOption.WRITE_BRANCH_LENGTH_VALUES, false );
            cp.setCheckbox( DisplayOption.WRITE_CONFIDENCE_VALUES, false );
            paint( mf, tp );
            ok[ 0 ] &= ck( ( tp.branchEventBoxesForTest().size() == 20 ) && ( tp.branchEventsRefusedForTest() == 0 ),
                           "without support values all twenty tips' events are drawn: " + tp.branchEventBoxesForTest().size() );
            cp.setCheckbox( DisplayOption.WRITE_CONFIDENCE_VALUES, true );
            for( int round = 1; round <= 3; ++round ) {
                paint( mf, tp ); // itself two paints: the second is the one measured
                ok[ 0 ] &= ck( tp.branchEventBoxesForTest().isEmpty() && ( tp.branchEventsRefusedForTest() == 20 ),
                               "with support values in their way none is drawn, paint after paint (round " + round + "): "
                                       + tp.branchEventBoxesForTest().size() + " drawn, " + tp.branchEventsRefusedForTest()
                                       + " left out" );
            }
            mf.dispose();
        } );
        return ok[ 0 ];
    }

    /**
     * What is in an event's way, root at the left. Tip "short" hangs from a branch far shorter than its events'
     * text, which therefore runs into its own name: left out. Tip "long" has the same events on a long branch:
     * drawn. Internal node "named" has a name that fills its short branch: its events give way to the name.
     * With Auto-hide off all three are drawn.
     */
    private static boolean inTheWay() throws Exception {
        final boolean[] ok = { true };
        final Phylogeny phy = newick( "((short_tip_with_a_name:0.01,other:0.2)a_long_internal_name:0.05,(long:1,far:1)plain:0.4)r" );
        final String[] e = { "S:D614G", "S:N501Y", "nuc:A23063T", "nuc:C241T" };
        events( phy.getNode( "short_tip_with_a_name" ), e );
        events( phy.getNode( "long" ), e );
        events( phy.getNode( "a_long_internal_name" ), e );
        final long short_id = phy.getNode( "short_tip_with_a_name" ).getId();
        final long long_id = phy.getNode( "long" ).getId();
        final long named_id = phy.getNode( "a_long_internal_name" ).getId();
        final MainFrame mf = open( phy );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
            final ControlPanel cp = mf.getMainPanel().getControlPanel();
            tp.setPhylogenyGraphicsType( PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
            tp.setTreeOrientation( TREE_ORIENTATION.ROOT_LEFT );
            ok[ 0 ] &= ck( tp.shows( DisplayOption.SHOW_BRANCH_EVENTS ) && tp.shows( DisplayOption.DYNAMICALLY_HIDE_DATA )
                    && tp.shows( DisplayOption.SHOW_NODE_NAMES ) && tp.isShowInternalDataForThisTab(),
                           "events, Auto-hide, names and internal data are on as the tree opens" );
            paint( mf, tp );
            Map<Long, float[]> boxes = tp.branchEventBoxesForTest();
            ok[ 0 ] &= ck( boxes.containsKey( long_id ), "events on a long branch are drawn" );
            ok[ 0 ] &= ck( !boxes.containsKey( short_id ), "events that would run into a tip's name are left out" );
            ok[ 0 ] &= ck( !boxes.containsKey( named_id ), "events that would run into an internal node's name are left out" );
            ok[ 0 ] &= ck( tp.branchEventsRefusedForTest() == 2, "two left out: " + tp.branchEventsRefusedForTest() );
            cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, false );
            paint( mf, tp );
            boxes = tp.branchEventBoxesForTest();
            ok[ 0 ] &= ck( boxes.containsKey( long_id ) && boxes.containsKey( short_id ) && boxes.containsKey( named_id )
                    && ( tp.branchEventsRefusedForTest() == 0 ), "with Auto-hide off every branch's events are drawn" );
            cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, true );
            // the radial layouts: a mark that would cross another branch is left out, and comes back without Auto-hide
            for( final PHYLOGENY_GRAPHICS_TYPE type : new PHYLOGENY_GRAPHICS_TYPE[] { PHYLOGENY_GRAPHICS_TYPE.CIRCULAR,
                    PHYLOGENY_GRAPHICS_TYPE.UNROOTED } ) {
                tp.setPhylogenyGraphicsType( type );
                cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, true );
                paint( mf, tp );
                final int drawn = tp.branchEventBoxesForTest().size();
                final int refused = tp.branchEventsRefusedForTest();
                ok[ 0 ] &= ck( tp.branchEventBoxesForTest().containsKey( long_id ) && ( refused >= 1 ) && ( ( drawn + refused ) == 3 ),
                               "the long branch's events are drawn, a short one's are not (" + type + "): " + drawn + ", " + refused );
                cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, false );
                paint( mf, tp );
                ok[ 0 ] &= ck( ( tp.branchEventBoxesForTest().size() == 3 ) && ( tp.branchEventsRefusedForTest() == 0 ),
                               "with Auto-hide off all three are drawn (" + type + ")" );
            }
            mf.dispose();
        } );
        return ok[ 0 ];
    }

    // ---- events take what names and numbers left, whichever node those belong to -------------------------------

    private static boolean ink( final int rgb, final int background ) {
        return ( Math.abs( ( ( rgb >> 16 ) & 0xff ) - ( ( background >> 16 ) & 0xff ) )
                + Math.abs( ( ( rgb >> 8 ) & 0xff ) - ( ( background >> 8 ) & 0xff ) )
                + Math.abs( ( rgb & 0xff ) - ( background & 0xff ) ) ) > 96;
    }

    /** How many ink pixels of {@code off} are no ink in {@code on}: what switching the events on took away. */
    private static int inkLost( final BufferedImage off, final BufferedImage on ) {
        final int background = off.getRGB( 0, 0 );
        int n = 0;
        for( int y = 0; y < off.getHeight(); ++y ) {
            for( int x = 0; x < off.getWidth(); ++x ) {
                if ( ink( off.getRGB( x, y ), background ) && !ink( on.getRGB( x, y ), background ) ) {
                    ++n;
                }
            }
        }
        return n;
    }

    /**
     * Twelve groups (x, (a, b)named)N on a very short branch: N's long events start at the root and run under the
     * branch of N's child "named", three quarters of a row higher, where its support value stands and beside
     * which its name is written -- both placed AFTER N in tree order. In every layout, switching the events on
     * takes no ink away (no name, no number), and no event text lies on an internal node's name. The root states
     * events too and shows none; the tip's at the right edge in root top / bottom neither, and no text at all leaves the
     * panel; the triangular type shows none in any orientation.
     */
    private static boolean afterTheWholeTree() throws Exception {
        final boolean[] ok = { true };
        final StringBuilder nh = new StringBuilder( "(" );
        for( int i = 0; i < 12; ++i ) {
            nh.append( i > 0 ? "," : "" ).append( "(x" ).append( i ).append( ":1,(a" ).append( i ).append( ":" )
                    .append( 0.6 + ( 0.05 * ( i % 5 ) ) ).append( ",b" ).append( i ).append( ":1)named" ).append( i )
                    .append( ":0.3)N" ).append( i ).append( ":0.02" );
        }
        final Phylogeny phy = newick( nh.append( ")r" ).toString() );
        final String[] e = { "ORF1ab:a_long_event_number_one", "ORF1ab:a_long_event_number_two",
                "ORF1ab:a_long_event_number_three", "nuc:A1G" };
        for( int i = 0; i < 12; ++i ) {
            events( phy.getNode( "N" + i ), e );
            phy.getNode( "N" + i ).setName( "" );
            phy.getNode( "named" + i ).getBranchData()
                    .addConfidence( new org.forester.phylogeny.data.Confidence( 95, "bootstrap" ) );
        }
        events( phy.getRoot(), e );
        events( phy.getNode( "b11" ), e );
        events( phy.getNode( "x0" ), e ); // the first tip and the last: one of them is at the right edge
        events( phy.getNode( "b5" ), e );
        final long root_id = phy.getRoot().getId();
        final long last_id = phy.getNode( "b11" ).getId();
        final long first_id = phy.getNode( "x0" ).getId();
        final long mid_id = phy.getNode( "b5" ).getId();
        final MainFrame mf = open( phy );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
            final ControlPanel cp = mf.getMainPanel().getControlPanel();
            tp.recordNamesForTest( true );
            int drawn_in_all = 0, refused_in_all = 0;
            for( final boolean lengths : new boolean[] { false, true } ) {
                for( final Object[] l : LAYOUTS ) {
                    tp.setPhylogenyGraphicsType( ( PHYLOGENY_GRAPHICS_TYPE ) l[ 1 ] );
                    tp.setTreeOrientation( ( TREE_ORIENTATION ) l[ 2 ] );
                    final String where = " (" + l[ 0 ] + ( lengths ? ", lengths shown)" : ")" );
                    cp.setCheckbox( DisplayOption.WRITE_BRANCH_LENGTH_VALUES, lengths );
                    cp.setCheckbox( DisplayOption.WRITE_CONFIDENCE_VALUES, true );
                    cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, true );
                    cp.setCheckbox( DisplayOption.SHOW_BRANCH_EVENTS, false );
                    final BufferedImage off = paint( mf, tp );
                    ok[ 0 ] &= ck( tp.branchEventBoxesForTest().isEmpty(), "switched off, no events are drawn" + where );
                    cp.setCheckbox( DisplayOption.SHOW_BRANCH_EVENTS, true );
                    final BufferedImage on = paint( mf, tp );
                    final Map<Long, float[]> boxes = new java.util.HashMap<Long, float[]>( tp.branchEventBoxesForTest() );
                    drawn_in_all += boxes.size();
                    refused_in_all += tp.branchEventsRefusedForTest();
                    final int lost = inkLost( off, on );
                    ok[ 0 ] &= ck( lost == 0, "switching the events on takes no name and no number away: " + lost
                            + " ink pixels lost" + where );
                    ok[ 0 ] &= ck( !boxes.containsKey( root_id ), "the root's events are not written" + where );
                    final boolean radial = ( l[ 1 ] != PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
                    for( final Map.Entry<Long, float[]> b : boxes.entrySet() ) {
                        final float[] f = b.getValue();
                        if ( !radial ) {
                            ok[ 0 ] &= ck( ( f[ 0 ] >= 0 ) && ( ( f[ 0 ] + f[ 2 ] ) <= tp.getWidth() ) && ( f[ 1 ] >= 0 )
                                    && ( ( f[ 1 ] + f[ 3 ] ) <= tp.getHeight() ), "an event text stays on the canvas" + where );
                            for( final Map.Entry<String, java.awt.geom.Rectangle2D> name : tp.namesDrawnForTest().entrySet() ) {
                                ok[ 0 ] &= ck( !name.getKey().startsWith( "i" ) || !name.getValue()
                                        .intersects( f[ 0 ] + 1, f[ 1 ] + 1, f[ 2 ] - 2, f[ 3 ] - 2 ),
                                               "no event text lies on an internal node's name (" + name.getKey() + ")" + where );
                            }
                        }
                    }
                    if ( l[ 2 ] != TREE_ORIENTATION.ROOT_LEFT ) {
                        cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, false );
                        paint( mf, tp );
                        ok[ 0 ] &= ck( tp.branchEventBoxesForTest().containsKey( mid_id )
                                && ( tp.branchEventBoxesForTest().containsKey( last_id ) != tp.branchEventBoxesForTest()
                                        .containsKey( first_id ) ),
                                       "with Auto-hide off a tip in the middle shows its events, and of the two outermost tips the one at the left edge only"
                                               + where );
                        cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, true );
                    }
                }
            }
            ok[ 0 ] &= ck( ( drawn_in_all > 0 ) && ( refused_in_all > 0 ), "the fixture has events drawn and events left out: "
                    + drawn_in_all + ", " + refused_in_all );
            for( final TREE_ORIENTATION o : new TREE_ORIENTATION[] { TREE_ORIENTATION.ROOT_LEFT, TREE_ORIENTATION.ROOT_TOP,
                    TREE_ORIENTATION.ROOT_BOTTOM } ) {
                tp.setPhylogenyGraphicsType( PHYLOGENY_GRAPHICS_TYPE.TRIANGULAR );
                tp.setTreeOrientation( o );
                cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, false );
                paint( mf, tp );
                ok[ 0 ] &= ck( tp.branchEventBoxesForTest().isEmpty(), "the triangular type shows no events (" + o + ")" );
            }
            mf.dispose();
        } );
        return ok[ 0 ];
    }

    /** Reset to Defaults in a subtree view that shows no event: the tab's switch is as the WHOLE tree opened. */
    private static boolean resetInAView() throws Exception {
        final boolean[] ok = { true };
        final Phylogeny phy = newick( "((a:1,b:1)quiet:1,(c:1,d:1)loud:1)r" );
        events( phy.getNode( "c" ), "S:D614G" );
        final MainFrame mf = open( phy );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
            tp.setPhylogenyGraphicsType( PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
            tp.setTreeOrientation( TREE_ORIENTATION.ROOT_LEFT );
            ok[ 0 ] &= ck( tp.shows( DisplayOption.SHOW_BRANCH_EVENTS ), "the tree opens with its events shown" );
            tp.subTree( tp.getPhylogeny().getNode( "quiet" ) );
            ok[ 0 ] &= ck( tp.isCurrentTreeIsSubtree() && !Rerooting.hasBranchEvents( tp.getPhylogeny() ),
                           "the view is a subtree that states no event" );
            mf.resetToDefaults();
            ok[ 0 ] &= ck( tp.shows( DisplayOption.SHOW_BRANCH_EVENTS ),
                           "Reset to Defaults in that view leaves the events on, as the whole tree opened" );
            mf.dispose();
        } );
        return ok[ 0 ];
    }

    /**
     * Root top / bottom: eight pairs (B, A). B's events are written beside the middle of its long branch and run
     * to the right, across the next columns. Where A is a shorter tip, ending just above their line, its label hangs in their way: left
     * out. In the twin every A is as long as B, so the labels start below the events: drawn (at least seven of the eight).
     */
    private static boolean verticalTipLabels() throws Exception {
        final boolean[] ok = { true };
        for( final boolean label_in_way : new boolean[] { true, false } ) {
            final StringBuilder nh = new StringBuilder( "(" );
            for( int i = 0; i < 8; ++i ) {
                nh.append( i > 0 ? "," : "" ).append( "(B" ).append( i ).append( ":5,a_tip_with_a_very_long_name_number_" )
                        .append( i ).append( label_in_way ? ":2" : ":5" ).append( "):1" );
            }
            final Phylogeny phy = newick( nh.append( ")r" ).toString() );
            for( int i = 0; i < 8; ++i ) {
                events( phy.getNode( "B" + i ), "S:D614G", "S:N501Y", "S:A1G" ); // wider than a column, narrower than two
            }
            final MainFrame mf = open( phy );
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                final ControlPanel cp = mf.getMainPanel().getControlPanel();
                tp.setPhylogenyGraphicsType( PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
                for( final TREE_ORIENTATION o : new TREE_ORIENTATION[] { TREE_ORIENTATION.ROOT_TOP, TREE_ORIENTATION.ROOT_BOTTOM } ) {
                    tp.setTreeOrientation( o );
                    cp.setCheckbox( DisplayOption.WRITE_BRANCH_LENGTH_VALUES, false );
                    cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, true );
                    paint( mf, tp );
                    final int drawn = tp.branchEventBoxesForTest().size();
                    if ( label_in_way ) {
                        ok[ 0 ] &= ck( ( drawn == 0 ) && ( tp.branchEventsRefusedForTest() == 8 ),
                                       "events that would lie across a tip's label are left out (" + o + "): " + drawn + " drawn" );
                        cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, false );
                        paint( mf, tp );
                        ok[ 0 ] &= ck( tp.branchEventBoxesForTest().size() >= 7,
                                       "...and drawn with Auto-hide off (" + o + "): " + tp.branchEventBoxesForTest().size() );
                    }
                    else {
                        ok[ 0 ] &= ck( drawn >= 7, "events above the tips' labels are drawn (" + o + "): " + drawn );
                    }
                }
                mf.dispose();
            } );
        }
        return ok[ 0 ];
    }

    /**
     * Root at the left, names hidden: the deepest tips hang from very short branches, so their events, written
     * from the branch's start, would run past the tree's right edge and off the canvas. They are not written,
     * with Auto-hide on or off; the tip on the long branch shows its own.
     */
    private static boolean canvasEdge() throws Exception {
        final boolean[] ok = { true };
        final Phylogeny phy = newick( "(far:5,(deep:0.01,other:0.01):10)r" );
        final String[] e = { "ORF1ab:a_long_event_number_one", "ORF1ab:a_long_event_number_two",
                "ORF1ab:a_long_event_number_three", "nuc:A1G" };
        events( phy.getNode( "deep" ), e );
        events( phy.getNode( "far" ), e );
        final long deep_id = phy.getNode( "deep" ).getId();
        final long far_id = phy.getNode( "far" ).getId();
        final MainFrame mf = open( phy );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
            final ControlPanel cp = mf.getMainPanel().getControlPanel();
            tp.setPhylogenyGraphicsType( PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
            tp.setTreeOrientation( TREE_ORIENTATION.ROOT_LEFT );
            cp.setCheckbox( DisplayOption.SHOW_NODE_NAMES, false );
            cp.setCheckbox( DisplayOption.WRITE_BRANCH_LENGTH_VALUES, false );
            for( final boolean auto_hide : new boolean[] { true, false } ) {
                cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, auto_hide );
                paint( mf, tp );
                final Map<Long, float[]> boxes = tp.branchEventBoxesForTest();
                ok[ 0 ] &= ck( boxes.containsKey( far_id ) && !boxes.containsKey( deep_id ),
                               "events that would run off the canvas are not written, the others are (Auto-hide " + auto_hide + ")" );
                for( final float[] f : boxes.values() ) {
                    ok[ 0 ] &= ck( ( f[ 0 ] + f[ 2 ] ) <= tp.getWidth(), "an event text ends on the canvas" );
                }
            }
            mf.dispose();
        } );
        return ok[ 0 ];
    }

    /**
     * Circular and unrooted, events and a support value on every branch, lengths shown, names off: three trees
     * (found by search) on which events written together with their own branch's numbers cost LATER branches
     * their numbers, and on which two branches' events lie across each other unless the first holds its place.
     * Every number drawn without the events is drawn with them, and no two event marks share a place.
     */
    private static boolean radialOrder() throws Exception {
        final boolean[] ok = { true };
        final String[] trees = {
                "(((((t0:1,(t1:2,t2:1):0.1):1,t3:0.2):2,t4:0.2):1,((t5:2,t6:0.5):2,t7:1):0.3):0.3,(t8:0.5,((((t9:2,t10:2):2,t11:0.2):2,(t12:0.2,t13:1):1):1,(t14:1,t15:1):0.1):0.1):0.1)r",
                "((t0:0.2,((t1:2,t2:1):1,(t3:2,t4:1):0.1):2):2,(t5:2,(t6:0.2,t7:0.5):0.1):0.1)r",
                "((t0:1,t1:0.2):0.3,((t2:0.2,((t3:2,t4:1):1,(t5:0.2,t6:0.5):0.3):2):0.1,t7:0.2):2)r" };
        final int[] seen = new int[ 2 ];
        for( final String nh : trees ) {
            final Phylogeny phy = newick( nh );
            for( final org.forester.phylogeny.iterators.PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext(); ) {
                final PhylogenyNode n = it.next();
                if ( n.isRoot() ) {
                    continue;
                }
                events( n, "S:D614G", "S:N501Y" );
                if ( !n.isExternal() ) {
                    n.getBranchData().addConfidence( new org.forester.phylogeny.data.Confidence( 95, "bootstrap" ) );
                }
            }
            final MainFrame mf = open( phy );
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                final ControlPanel cp = mf.getMainPanel().getControlPanel();
                for( final PHYLOGENY_GRAPHICS_TYPE type : new PHYLOGENY_GRAPHICS_TYPE[] { PHYLOGENY_GRAPHICS_TYPE.CIRCULAR,
                        PHYLOGENY_GRAPHICS_TYPE.UNROOTED } ) {
                    tp.setPhylogenyGraphicsType( type );
                    cp.setCheckbox( DisplayOption.WRITE_BRANCH_LENGTH_VALUES, true );
                    cp.setCheckbox( DisplayOption.WRITE_CONFIDENCE_VALUES, true );
                    cp.setCheckbox( DisplayOption.SHOW_NODE_NAMES, false );
                    cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, true );
                    final List<java.util.Set<Long>> numbers = new java.util.ArrayList<java.util.Set<Long>>();
                    for( final boolean on : new boolean[] { false, true } ) {
                        cp.setCheckbox( DisplayOption.SHOW_BRANCH_EVENTS, on );
                        mf.showWhole();
                        tp.paintImmediately( 0, 0, tp.getWidth(), tp.getHeight() );
                        tp.recordBranchEventBoxesForTest( true );
                        tp.setRecordRadialNumberClaimsForTest( true );
                        final BufferedImage img = new BufferedImage( tp.getWidth(), tp.getHeight(), BufferedImage.TYPE_INT_RGB );
                        final Graphics2D g = img.createGraphics();
                        tp.printAll( g );
                        g.dispose();
                        final java.util.Set<Long> granted = new java.util.TreeSet<Long>();
                        for( final org.forester.phylogeny.iterators.PhylogenyNodeIterator it = tp.getPhylogeny()
                                .iteratorPreorder(); it.hasNext(); ) {
                            final PhylogenyNode n = it.next();
                            final float[] c = tp.radialNumberClaimForTest( n );
                            if ( ( c != null ) && ( c[ 10 ] == 1f ) ) {
                                granted.add( n.getId() );
                            }
                        }
                        numbers.add( granted );
                    }
                    tp.setRecordRadialNumberClaimsForTest( false );
                    final java.util.Set<Long> lost = new java.util.TreeSet<Long>( numbers.get( 0 ) );
                    lost.removeAll( numbers.get( 1 ) );
                    ok[ 0 ] &= ck( lost.isEmpty(), "switching the events on costs no branch its numbers (" + type + "): "
                            + lost.size() + " of " + numbers.get( 0 ).size() + " lost" );
                    final List<float[]> boxes = new java.util.ArrayList<float[]>( tp.branchEventBoxesForTest().values() );
                    for( int i = 0; i < boxes.size(); ++i ) {
                        for( int j = i + 1; j < boxes.size(); ++j ) {
                            final float[] p = boxes.get( i ), q = boxes.get( j );
                            ok[ 0 ] &= ck( !( ( p[ 0 ] < ( q[ 0 ] + q[ 2 ] ) ) && ( q[ 0 ] < ( p[ 0 ] + p[ 2 ] ) )
                                    && ( p[ 1 ] < ( q[ 1 ] + q[ 3 ] ) ) && ( q[ 1 ] < ( p[ 1 ] + p[ 3 ] ) ) ),
                                           "no two branches' event marks share a place (" + type + ")" );
                        }
                    }
                    seen[ 0 ] += numbers.get( 0 ).size();
                    seen[ 1 ] += boxes.size();
                }
                mf.dispose();
            } );
        }
        return ok[ 0 ] && ck( ( seen[ 0 ] > 10 ) && ( seen[ 1 ] > 5 ), "the trees show numbers and events: " + seen[ 0 ] + ", "
                + seen[ 1 ] );
    }

    /**
     * Root top / bottom: two neighbouring clades, each with a long name written to the left of its branch and
     * events written to the right of it, at the same depth. One clade's events would run into the other's name:
     * left out, so no event text lies on a name; with the names hidden, or Auto-hide off, both are drawn.
     */
    private static boolean verticalNames() throws Exception {
        final boolean[] ok = { true };
        final Phylogeny phy = newick( "(left_filler:5,(a:1,b:1)a_clade_with_a_very_very_very_long_name_one:4,"
                + "(c:1,d:1)a_clade_with_a_very_very_very_long_name_two:4,right_filler:5)r" );
        final String[] e = { "ORF1ab:a_long_event_number_one", "ORF1ab:a_long_event_number_two" };
        for( final PhylogenyNode n : phy.getRoot().getDescendants() ) {
            if ( n.isInternal() ) {
                events( n, e ); // (the fillers keep both clades away from the canvas edges)
            }
        }
        final MainFrame mf = open( phy );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
            final ControlPanel cp = mf.getMainPanel().getControlPanel();
            tp.recordNamesForTest( true );
            tp.setPhylogenyGraphicsType( PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
            for( final TREE_ORIENTATION o : new TREE_ORIENTATION[] { TREE_ORIENTATION.ROOT_TOP, TREE_ORIENTATION.ROOT_BOTTOM } ) {
                tp.setTreeOrientation( o );
                cp.setCheckbox( DisplayOption.WRITE_BRANCH_LENGTH_VALUES, false );
                cp.setCheckbox( DisplayOption.SHOW_NODE_NAMES, true );
                cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, true );
                paint( mf, tp );
                int names = 0;
                for( final Map.Entry<String, java.awt.geom.Rectangle2D> name : tp.namesDrawnForTest().entrySet() ) {
                    names += name.getKey().startsWith( "i" ) ? 1 : 0;
                    for( final float[] f : tp.branchEventBoxesForTest().values() ) {
                        ok[ 0 ] &= ck( !name.getKey().startsWith( "i" ) || !name.getValue().intersects( f[ 0 ] + 1, f[ 1 ] + 1,
                                                                                                     f[ 2 ] - 2, f[ 3 ] - 2 ),
                                       "no event text lies on an internal node's name (" + o + ")" );
                    }
                }
                ok[ 0 ] &= ck( ( names == 2 ) && ( tp.branchEventBoxesForTest().size() == 1 ) && ( tp.branchEventsRefusedForTest() == 1 ),
                               "both names are written and one clade's events give way (" + o + "): " + names + " names, "
                                       + tp.branchEventBoxesForTest().size() + " drawn" );
                cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, false );
                paint( mf, tp );
                ok[ 0 ] &= ck( tp.branchEventBoxesForTest().size() == 2, "with Auto-hide off both are drawn (" + o + "): " + tp.branchEventBoxesForTest().size() + ", left out "
                                       + tp.branchEventsRefusedForTest() + ", panel " + tp.getWidth() );
                cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, true );
                cp.setCheckbox( DisplayOption.SHOW_NODE_NAMES, false );
                paint( mf, tp );
                ok[ 0 ] &= ck( tp.branchEventBoxesForTest().size() == 2, "with the names hidden both are drawn (" + o + ")" );
            }
            mf.dispose();
        } );
        return ok[ 0 ];
    }
}
