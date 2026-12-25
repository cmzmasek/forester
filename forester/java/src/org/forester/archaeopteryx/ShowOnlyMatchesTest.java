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
import java.awt.event.MouseEvent;
import java.awt.image.BufferedImage;
import java.io.File;
import java.util.ArrayList;
import java.util.List;
import java.util.TreeSet;

import javax.swing.SwingUtilities;

import org.forester.archaeopteryx.Options.PHYLOGENY_GRAPHICS_TYPE;
import org.forester.archaeopteryx.Options.TREE_ORIENTATION;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;

/**
 * "Show Only Matches" in the window: the switch and its chip, what the searches narrow the tree to (one box, two,
 * Inverse, no match), that the picture is the picture of the pruned tree in all five layouts, and that the tree
 * itself keeps every tip: its files, its edits, undo, re-rooting, a subtree view and Reset. The rule for which tips a
 * search speaks for is SearchTipsTest's.
 */
public final class ShowOnlyMatchesTest {

    private static final String     DEMO    = "forester/demo/show-only-matches.xml";
    private static final String     ASIA    = "A/Hanoi/2011, A/duck/Hunan/2011, A/isolate_17/2012, A/isolate_22/2013";
    private static final Object[][] LAYOUTS = {
            { "root at the left", PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR, TREE_ORIENTATION.ROOT_LEFT },
            { "root at the top", PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR, TREE_ORIENTATION.ROOT_TOP },
            { "root at the bottom", PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR, TREE_ORIENTATION.ROOT_BOTTOM },
            { "circular", PHYLOGENY_GRAPHICS_TYPE.CIRCULAR, TREE_ORIENTATION.ROOT_LEFT },
            { "unrooted", PHYLOGENY_GRAPHICS_TYPE.UNROOTED, TREE_ORIENTATION.ROOT_LEFT } };

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( ok ? "ShowOnlyMatches: OK." : "ShowOnlyMatches: FAILED." );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        try {
            if ( GraphicsEnvironment.isHeadless() ) {
                return true;
            }
            boolean ok = theSwitch();
            ok &= theChip();
            ok &= twoSearches();
            ok &= theTreeKeepsEveryTip();
            ok &= edits();
            ok &= views();
            ok &= whatTheTreeIs();
            ok &= timeAndDivergence();
            ok &= reset();
            ok &= fiveLayouts();
            return ok;
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
    }

    private static boolean ck( final boolean b, final String what ) {
        if ( !b ) {
            System.out.println( "ShowOnlyMatchesTest FAILED: " + what );
        }
        return b;
    }

    private static boolean eq( final String got, final String want, final String what ) {
        return ck( want.equals( got ), what + ": got \"" + got + "\", expected \"" + want + "\"" );
    }

    private static MainFrame open( final Phylogeny phy ) throws Exception {
        final MainFrame[] mf = new MainFrame[ 1 ];
        SwingUtilities.invokeAndWait( () -> {
            mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] {}, new Configuration(), "show only matches" );
            AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { phy }, "show only matches", "", mf[ 0 ].getConfiguration(),
                                           mf[ 0 ].getMainPanel() );
            mf[ 0 ]._window.setSize( 1300, 850 );
            mf[ 0 ]._window.validate();
        } );
        return mf[ 0 ];
    }

    private static void close( final MainFrame mf ) throws Exception {
        SwingUtilities.invokeAndWait( () -> mf._window.dispose() );
    }

    /** Lets what the last step queued (the tree narrowed again after work on it) happen. */
    private static void settle() throws Exception {
        SwingUtilities.invokeAndWait( () -> {
        } );
        SwingUtilities.invokeAndWait( () -> {
        } );
    }

    private static Phylogeny read( final String path ) throws Exception {
        return FigureRenderer.readTrees( new File( System.getProperty( "user.dir" ), path ) )[ 0 ];
    }

    /** The tips the tree on display reaches from its root, sorted. */
    private static String shown( final TreePanel tp ) {
        final TreeSet<String> names = new TreeSet<>();
        for( final PhylogenyNodeIterator it = tp.getPhylogeny().iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( n.isExternal() ) {
                names.add( n.getName() );
            }
        }
        return String.join( ", ", names );
    }

    private static String counts( final TreePanel tp ) {
        final int[] c = tp.tipFilterCounts();
        return ( c == null ) ? "all" : ( c[ 0 ] + " of " + c[ 1 ] );
    }

    private static void search( final ControlPanel cp, final String a ) {
        cp.getSearchTextField0().setText( a );
        cp.search0();
    }

    private static void paint( final MainFrame mf, final TreePanel tp ) {
        tp.paintImmediately( 0, 0, tp.getWidth(), tp.getHeight() );
        final BufferedImage img = new BufferedImage( tp.getWidth(), tp.getHeight(), BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = img.createGraphics();
        tp.printAll( g );
        g.dispose();
    }

    // ---- the switch -------------------------------------------------------------------------------------------

    private static boolean theSwitch() throws Exception {
        final boolean[] ok = { true };
        final Phylogeny demo = read( DEMO );
        // a field that one tip alone has, a tip the search below holds back
        demo.getNode( "A/Perth/2014" ).getNodeData().getProperties()
                .addProperty( new org.forester.phylogeny.data.Property( "data:lab", "Melbourne", "", "xsd:string",
                                                                        org.forester.phylogeny.data.Property.AppliesTo.NODE ) );
        final MainFrame mf = open( demo );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
            final ControlPanel cp = mf.getMainPanel().getControlPanel();
            ok[ 0 ] &= ck( !cp.isShowOnlyMatches() && !mf.getOptions().isShowOnlyMatches(), "off when the program starts" );
            search( cp, "Asia" );
            ok[ 0 ] &= eq( counts( tp ), "all", "a search alone holds no tip back" );
            ok[ 0 ] &= ck( tp.tipFilterChipText() == null, "no chip without the switch" );
            final int changes = tp.tipFilterChangesForTest();
            cp.setShowOnlyMatches( true );
            ok[ 0 ] &= ck( mf.getOptions().isShowOnlyMatches(), "the switch is an option" );
            ok[ 0 ] &= eq( counts( tp ), "4 of 14", "Asia, the switch on" );
            ok[ 0 ] &= eq( shown( tp ), ASIA, "Asia: its two tips, and the two silent ones under the node that states it" );
            ok[ 0 ] &= eq( String.valueOf( tp.tipFilterChipText() ), "4 of 14 tips shown", "the chip" );
            ok[ 0 ] &= ck( tp.getPhylogeny().getNumberOfExternalNodes() == 4, "the tree on display has four tips" );
            ok[ 0 ] &= ck( tp.tipFilterChangesForTest() == ( changes + 1 ), "one change of the tips shown" );
            // the tree is laid out on the tips shown: four rows fill the window that fourteen filled before
            paint( mf, tp );
            double top = Double.MAX_VALUE;
            double bottom = -Double.MAX_VALUE;
            for( final PhylogenyNodeIterator it = tp.getPhylogeny().iteratorPreorder(); it.hasNext(); ) {
                final PhylogenyNode n = it.next();
                if ( n.isExternal() ) {
                    top = Math.min( top, n.getYcoord() );
                    bottom = Math.max( bottom, n.getYcoord() );
                }
            }
            ok[ 0 ] &= ck( ( bottom - top ) > ( tp.getVisibleRect().height * 0.6 ), "the four tips are spread over the window: " + ( bottom - top )
                    + " px of " + tp.getVisibleRect().height );
            // a node selected by hand is highlighted, and holds no tip back
            tp.selectNode( tp.getPhylogeny().getNode( "A/Hanoi/2011" ) );
            search( cp, "Asia" );
            ok[ 0 ] &= eq( counts( tp ), "4 of 14", "a tip selected by hand narrows nothing" );
            tp.selectNode( tp.getPhylogeny().getNode( "A/Hanoi/2011" ) );
            ok[ 0 ] &= eq( new java.util.TreeMap<>( tp.getPropertyColorScheme().getValueCounts() ).toString(), "{Avian=1, Human=3}",
                           "the legend counts the tips shown" );
            search( cp, "Asia" );
            ok[ 0 ] &= ck( tp.tipFilterChangesForTest() == ( changes + 1 ), "the same search again changes nothing" );
            ok[ 0 ] &= eq( counts( tp ), "4 of 14", "the same search again" );
            search( cp, "swine_2009" );
            ok[ 0 ] &= eq( shown( tp ), "A/Mexico/2009, A/swine/Iowa/2009, A/swine/Ohio/2009", "a clade found by its name is shown whole" );
            ok[ 0 ] &= eq( String.valueOf( tp.tipFilterChipText() ), "3 of 14 tips shown", "the chip follows the search" );
            search( cp, "zebra" );
            ok[ 0 ] &= eq( counts( tp ), "all", "no tip matches: every tip is shown" );
            ok[ 0 ] &= ck( tp.tipFilterNoMatch() == 14, "... and the note counts them: " + tp.tipFilterNoMatch() );
            ok[ 0 ] &= eq( String.valueOf( tp.tipFilterChipText() ), "No tip matches: all 14 shown", "the note" );
            search( cp, "" );
            ok[ 0 ] &= eq( counts( tp ), "all", "no search: every tip" );
            ok[ 0 ] &= ck( ( tp.tipFilterChipText() == null ) && ( tp.tipFilterNoMatch() == -1 ), "no search: no chip, no note" );
            search( cp, "A/" );
            ok[ 0 ] &= eq( counts( tp ), "all", "a search every tip matches holds none back" );
            ok[ 0 ] &= ck( tp.tipFilterChipText() == null, "... and says nothing" );
            search( cp, "Asia" );
            cp.setSearchInverseForTest( true );
            cp.search0();
            ok[ 0 ] &= eq( counts( tp ), "12 of 14", "Inverse: the tips among the hits, the two stating Asia gone" );
            ok[ 0 ] &= ck( !shown( tp ).contains( "Hanoi" ) && !shown( tp ).contains( "Hunan" ) && shown( tp ).contains( "isolate_17" ),
                           "Inverse: " + shown( tp ) );
            cp.setSearchInverseForTest( false );
            cp.search0();
            ok[ 0 ] &= eq( counts( tp ), "4 of 14", "Inverse off again" );
            search( cp, "asia" );
            ok[ 0 ] &= eq( counts( tp ), "4 of 14", "Match Case off: asia finds Asia" );
            cp.setSearchCaseSensitiveForTest( true );
            cp.search0();
            ok[ 0 ] &= ck( ( tp.tipFilterCounts() == null ) && ( tp.tipFilterNoMatch() == 14 ), "Match Case on: asia speaks for no tip, " + counts( tp ) );
            cp.setSearchCaseSensitiveForTest( false );
            search( cp, "Asia" );
            ok[ 0 ] &= eq( counts( tp ), "4 of 14", "Match Case off again" );
            // a search looks at every tip, also those held back: its fields and its suggestions
            String region = null;
            for( final String label : cp.searchFieldLabelsForTest( true ) ) {
                if ( label.toLowerCase().contains( "region" ) ) {
                    region = label;
                }
            }
            ok[ 0 ] &= ck( region != null, "precondition: a search field for the region among " + cp.searchFieldLabelsForTest( true ) );
            cp.setSearchFieldByLabelForTest( true, region );
            ok[ 0 ] &= ck( cp.autocompleteValuesForTest( true ).contains( "Oceania" ) && cp.autocompleteValuesForTest( true ).contains( "Africa" ),
                           "the suggestions are the whole tree's: " + cp.autocompleteValuesForTest( true ) );
            ok[ 0 ] &= eq( counts( tp ), "4 of 14", "asking for suggestions leaves the tree narrowed" );
            search( cp, "Africa" );
            ok[ 0 ] &= eq( shown( tp ), "A/teal/Cairo/2018", "a search finds a tip that was held back" );
            cp.rebuildSearchFields( true );
            ok[ 0 ] &= ck( cp.searchFieldLabelsForTest( true ).toString().toLowerCase().contains( "lab" ) && cp.searchFieldLabelsForTest( true ).contains( region ),
                           "the fields are the whole tree's: " + cp.searchFieldLabelsForTest( true ) );
            cp.setShowOnlyMatches( false );
            ok[ 0 ] &= eq( counts( tp ), "all", "switched off" );
            ok[ 0 ] &= ck( ( tp.getPhylogeny().getNumberOfExternalNodes() == 14 ) && ( tp.tipFilterChipText() == null ),
                           "switched off: fourteen tips, no chip" );
        } );
        close( mf );
        return ok[ 0 ];
    }

    // ---- the chip ---------------------------------------------------------------------------------------------

    private static boolean theChip() throws Exception {
        final boolean[] ok = { true };
        final MainFrame mf = open( read( DEMO ) );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
            final ControlPanel cp = mf.getMainPanel().getControlPanel();
            paint( mf, tp );
            ok[ 0 ] &= ck( tp.tipFilterChipCloseForTest() == null, "no chip, no control" );
            search( cp, "Asia" );
            cp.setShowOnlyMatches( true );
            for( final Object[] layout : LAYOUTS ) {
                tp.setPhylogenyGraphicsType( ( PHYLOGENY_GRAPHICS_TYPE ) layout[ 1 ] );
                tp.setTreeOrientation( ( TREE_ORIENTATION ) layout[ 2 ] );
                cp.showWhole();
                paint( mf, tp );
                final Rectangle close = tp.tipFilterChipCloseForTest();
                ok[ 0 ] &= ck( ( close != null ) && tp.getVisibleRect().contains( close ), "the chip's control is in view (" + layout[ 0 ] + "): " + close );
            }
            tp.setPhylogenyGraphicsType( PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
            cp.showWhole();
            paint( mf, tp );
            final Rectangle close = tp.tipFilterChipCloseForTest();
            if ( close == null ) {
                ok[ 0 ] = false;
                return;
            }
            final int x = close.x + ( close.width / 2 );
            final int y = close.y + ( close.height / 2 );
            ok[ 0 ] &= eq( String.valueOf( tp.getToolTipText( new MouseEvent( tp, MouseEvent.MOUSE_MOVED, 0, 0, x, y, 0, false ) ) ),
                           "Show every tip again", "the control says what it does" );
            final Rectangle legend = tp.getPropertyLegendBounds();
            ok[ 0 ] &= ck( ( legend != null ) && ( legend.y >= ( close.y + close.height ) ) && ( legend.x < ( close.x + close.width ) )
                    && ( ( legend.x + legend.width ) > close.x ), "the chip heads the legends: the Color-by legend stands under it, " + legend + " under " + close );
            // a picture of the filtered tree says so, without the control
            final int w = tp.getWidth();
            final int h = tp.getHeight();
            final BufferedImage with = new BufferedImage( w, h, BufferedImage.TYPE_INT_RGB );
            Graphics2D g = with.createGraphics();
            g.setColor( java.awt.Color.WHITE );
            g.fillRect( 0, 0, w, h );
            tp.paintPhylogeny( g, false, true, w, h, 0, 0 );
            g.dispose();
            ok[ 0 ] &= ck( tp.tipFilterChipCloseForTest() != null, "a picture leaves the screen's control alone" );
            final Rectangle in_picture = tp.tipFilterChipBoundsForTest();
            ok[ 0 ] &= ck( in_picture != null, "the picture carries the chip" );
            if ( in_picture != null ) {
                final Rectangle words = new Rectangle( in_picture.x + 3, in_picture.y + 3, in_picture.width - 6, in_picture.height - 6 );
                ok[ 0 ] &= ck( ink( with, words ) > 40, "the picture carries the count: " + ink( with, words ) + " px of ink in " + words );
            }
            // a click on the control shows every tip again and unticks the box
            tp.mouseClicked( new MouseEvent( tp, MouseEvent.MOUSE_CLICKED, 0, 0, x, y, 1, false, MouseEvent.BUTTON1 ) );
            ok[ 0 ] &= ck( !cp.isShowOnlyMatches() && !mf.getOptions().isShowOnlyMatches(), "the control unticks the box" );
            ok[ 0 ] &= eq( counts( tp ), "all", "the control shows every tip" );
            final BufferedImage without = new BufferedImage( w, h, BufferedImage.TYPE_INT_RGB );
            g = without.createGraphics();
            g.setColor( java.awt.Color.WHITE );
            g.fillRect( 0, 0, w, h );
            tp.paintPhylogeny( g, false, true, w, h, 0, 0 );
            g.dispose();
            ok[ 0 ] &= ck( tp.tipFilterChipBoundsForTest() == null, "no chip in a picture of the whole tree" );
            paint( mf, tp );
            ok[ 0 ] &= ck( tp.tipFilterChipCloseForTest() == null, "no chip after the click" );
            // the note of a search matching no tip has the control too, and switches off
            search( cp, "zebra" );
            cp.setShowOnlyMatches( true );
            paint( mf, tp );
            final Rectangle note = tp.tipFilterChipCloseForTest();
            ok[ 0 ] &= ck( note != null, "the note has the control" );
            final BufferedImage scrap = new BufferedImage( w, h, BufferedImage.TYPE_INT_RGB );
            g = scrap.createGraphics();
            tp.paintPhylogeny( g, false, true, w, h, 0, 0 );
            g.dispose();
            ok[ 0 ] &= ck( tp.tipFilterChipBoundsForTest() == null, "the note is the screen's: a picture has none" );
            paint( mf, tp );
            ok[ 0 ] &= ck( tp.tipFilterChipBoundsForTest() != null, "precondition: the screen has the note" );
            if ( note != null ) {
                final int nx = note.x + ( note.width / 2 );
                final int ny = note.y + ( note.height / 2 );
                ok[ 0 ] &= eq( String.valueOf( tp.getToolTipText( new MouseEvent( tp, MouseEvent.MOUSE_MOVED, 0, 0, nx, ny, 0, false ) ) ),
                               "Turn Show Only Matches off", "the note's control says what it does" );
                tp.mouseClicked( new MouseEvent( tp, MouseEvent.MOUSE_CLICKED, 0, 0, nx, ny, 1, false, MouseEvent.BUTTON1 ) );
                ok[ 0 ] &= ck( !cp.isShowOnlyMatches() && ( tp.tipFilterChipText() == null ), "the note's control switches off" );
            }
        } );
        close( mf );
        return ok[ 0 ];
    }

    private static int ink( final BufferedImage img, final Rectangle r ) {
        int n = 0;
        for( int y = Math.max( 0, r.y ); y < Math.min( img.getHeight(), r.y + r.height ); ++y ) {
            for( int x = Math.max( 0, r.x ); x < Math.min( img.getWidth(), r.x + r.width ); ++x ) {
                final int rgb = img.getRGB( x, y );
                if ( ( ( ( rgb >> 16 ) & 0xff ) + ( ( rgb >> 8 ) & 0xff ) + ( rgb & 0xff ) ) < 600 ) {
                    ++n;
                }
            }
        }
        return n;
    }

    // ---- two searches -----------------------------------------------------------------------------------------

    private static boolean twoSearches() throws Exception {
        final boolean[] ok = { true };
        final MainFrame mf = open( read( DEMO ) );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
            final ControlPanel cp = mf.getMainPanel().getControlPanel();
            cp.setShowOnlyMatches( true );
            cp.getSearchTextField0().setText( "Asia" );
            cp.search0();
            cp.getSearchTextField1().setText( "Avian" );
            cp.search1();
            ok[ 0 ] &= eq( counts( tp ), "6 of 14", "two searches side by side: the tips of either" );
            cp.setSearchCombineForTest( 1 );
            ok[ 0 ] &= eq( shown( tp ), "A/duck/Hunan/2011", "A AND B: the tips both speak for" );
            cp.setSearchCombineForTest( 2 );
            ok[ 0 ] &= eq( counts( tp ), "6 of 14", "A OR B" );
            cp.setSearchCombineForTest( 0 );
            cp.getSearchTextField0().setText( "" );
            cp.search0();
            ok[ 0 ] &= eq( shown( tp ), "A/duck/Hunan/2011, A/goose/Berlin/2013, A/teal/Cairo/2018", "the second box alone" );
            // a node's children are counted as the tree has them: birds has three, two of them shown
            cp.getSearchTextField1().setText( "" );
            cp.search1();
            search( cp, "Hunan,Berlin" );
            final PhylogenyNode birds = tp.getPhylogeny().getNode( "birds" );
            ok[ 0 ] &= ck( birds.getNumberOfDescendants() == 2, "precondition: two of the birds are shown, " + shown( tp ) );
            ok[ 0 ] &= ck( !tp.nodeMenuEntryApplies( NodeMenuEntry.SWAP, birds, null ), "Swap Descendants is not offered on a node with a third child held back" );
            ok[ 0 ] &= ck( birds.getNumberOfDescendants() == 2, "asking leaves the tree narrowed" );
        } );
        close( mf );
        return ok[ 0 ];
    }

    // ---- the tree keeps every tip -------------------------------------------------------------------------------

    private static boolean theTreeKeepsEveryTip() throws Exception {
        final boolean[] ok = { true };
        final MainFrame mf = open( read( DEMO ) );
        final File dir = java.nio.file.Files.createTempDirectory( "aptx-only-matches" ).toFile();
        final boolean[] narrowed_again = { false };
        SwingUtilities.invokeAndWait( () -> {
            try {
                final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                final ControlPanel cp = mf.getMainPanel().getControlPanel();
                search( cp, "Asia" );
                cp.setShowOnlyMatches( true );
                final File xml = new File( dir, "t.xml" );
                final File nh = new File( dir, "t.nh" );
                final File nex = new File( dir, "t.nex" );
                ok[ 0 ] &= ck( !MainFrame.writeAsPhyloXml( tp, mf.getOptions(), false, xml ), "phyloXML written" );
                ok[ 0 ] &= ck( !MainFrame.writeAsNewHampshire( tp, mf.getOptions(), false, nh ), "Newick written" );
                ok[ 0 ] &= ck( !MainFrame.writeAsNexus( tp, mf.getOptions(), false, nex ), "Nexus written" );
                for( final File f : new File[] { xml, nh, nex } ) {
                    final int tips = FigureRenderer.readTrees( f )[ 0 ].getNumberOfExternalNodes();
                    ok[ 0 ] &= ck( tips == 14, f.getName() + " holds every tip: " + tips );
                }
                ok[ 0 ] &= eq( counts( tp ), "4 of 14", "writing leaves the tree narrowed" );
                for( final TreeText.Format f : TreeText.Format.values() ) {
                    final String text = tp.readWholeTree( () -> TreeText.render( tp.getPhylogeny(), f, mf.getOptions().getNhConversionSupportValueStyle() ) );
                    ok[ 0 ] &= ck( text.contains( "A/Perth/2014" ) && text.contains( "A/teal/Cairo/2018" ), "the tree as text (" + f + ") holds every tip" );
                }
                tp.openTreeTextFrame( TreeText.Format.NEWICK );
                final String window_text = tp.treeTextFrameForTest().textForTest();
                ok[ 0 ] &= ck( window_text.contains( "A/Perth/2014" ) && window_text.contains( "A/Hanoi/2011" ), "the Tree as Text window holds every tip" );
                tp.treeTextFrameForTest().dispose();
                ok[ 0 ] &= eq( counts( tp ), "4 of 14", "reading leaves the tree narrowed" );
                ok[ 0 ] &= eq( shown( tp ), ASIA, "... to the same tips" );
                // the menu: a tool that may change the tree sees every tip; what looks at the picture does not ask
                ok[ 0 ] &= ck( mf.looksAtThePictureOnly( mf._write_to_png_item ) && mf.looksAtThePictureOnly( mf._show_scale_cbmi )
                        && mf.looksAtThePictureOnly( mf._export_node_data_item ), "a picture, a switch and the table of the tips shown see the tips shown" );
                ok[ 0 ] &= ck( !mf.looksAtThePictureOnly( mf._midpoint_root_item ) && !mf.looksAtThePictureOnly( mf._save_item )
                        && !mf.looksAtThePictureOnly( mf._save_all_item ) && !mf.looksAtThePictureOnly( mf._view_as_XML_item )
                        && !mf.looksAtThePictureOnly( mf._delete_selected_nodes_item ) && !mf.looksAtThePictureOnly( new javax.swing.JMenuItem( "new" ) ),
                               "a tool, a save and an entry nobody listed get the whole tree" );
                // ... a switch nobody listed leaves the picture as it is; a tool nobody listed gets every tip at once
                mf.actionPerformed( new java.awt.event.ActionEvent( new javax.swing.JCheckBoxMenuItem( "a switch" ), 0, "" ) );
                ok[ 0 ] &= ck( tp.getPhylogeny().getNumberOfExternalNodes() == 4, "a switch sees the tips shown" );
                mf.actionPerformed( new java.awt.event.ActionEvent( new javax.swing.JMenuItem( "a tool" ), 0, "" ) );
                ok[ 0 ] &= ck( tp.getPhylogeny().getNumberOfExternalNodes() == 14, "a tool sees every tip: " + tp.getPhylogeny().getNumberOfExternalNodes() );
                narrowed_again[ 0 ] = true;
            }
            catch ( final Exception e ) {
                e.printStackTrace();
                ok[ 0 ] = false;
            }
        } );
        settle();
        SwingUtilities.invokeAndWait( () -> {
            try {
                final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                final ControlPanel cp = mf.getMainPanel().getControlPanel();
                ok[ 0 ] &= ck( narrowed_again[ 0 ] && "4 of 14".equals( counts( tp ) ), "after the tool the tree is narrowed again: " + counts( tp ) );
                // a copied clade is the tree's clade, with every tip of it
                tp.runNodeMenuEntry( NodeMenuEntry.COPY_SUBTREE, tp.getPhylogeny().getNode( "inferred" ) );
                final Phylogeny copied = mf.getMainPanel().getCutOrCopiedTree();
                ok[ 0 ] &= ck( ( copied != null ) && ( copied.getNumberOfExternalNodes() == 6 ),
                               "Copy Subtree copies the whole clade: " + ( ( copied == null ) ? "nothing" : copied.getNumberOfExternalNodes() + " tips" ) );
                ok[ 0 ] &= eq( counts( tp ), "4 of 14", "copying leaves the tree narrowed" );
                // deleting what one cannot see is not offered
                final PhylogenyNode inferred = tp.getPhylogeny().getNode( "inferred" );
                ok[ 0 ] &= ck( !tp.nodeMenuEntryApplies( NodeMenuEntry.DELETE, inferred, null )
                        && !tp.nodeMenuEntryApplies( NodeMenuEntry.CUT_SUBTREE, inferred, null ), "no delete, no cut while tips are held back" );
                ok[ 0 ] &= eq( String.valueOf( tp.nodeMenuReason( NodeMenuEntry.DELETE, inferred, false, null ) ),
                               TreePanel.TIPS_HELD_BACK, "... and the entry says why" );
                ok[ 0 ] &= eq( String.valueOf( tp.nodeMenuReason( NodeMenuEntry.CUT_SUBTREE, inferred, false, null ) ),
                               TreePanel.TIPS_HELD_BACK, "... the cut too" );
                cp.setShowOnlyMatches( false );
                ok[ 0 ] &= ck( tp.nodeMenuEntryApplies( NodeMenuEntry.DELETE, tp.getPhylogeny().getNode( "inferred" ), null )
                        && tp.nodeMenuEntryApplies( NodeMenuEntry.CUT_SUBTREE, tp.getPhylogeny().getNode( "inferred" ), null ),
                               "both are offered again with every tip shown" );
            }
            catch ( final Exception e ) {
                e.printStackTrace();
                ok[ 0 ] = false;
            }
        } );
        close( mf );
        return ok[ 0 ];
    }

    // ---- edits ------------------------------------------------------------------------------------------------

    private static boolean edits() throws Exception {
        final boolean[] ok = { true };
        final MainFrame mf = open( read( DEMO ) );
        final TreePanel[] tpa = { null };
        final String[] asked_plain = { null };
        final Phylogeny[] replaced = { null };
        final String[] asked_narrowed = { null };
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
            tpa[ 0 ] = tp;
            final ControlPanel cp = mf.getMainPanel().getControlPanel();
            search( cp, "Asia" );
            cp.setShowOnlyMatches( true );
            // an edit: the step taken first remembers every tip, and the edit is made on the whole tree
            tp.pushUndoCheckpoint( "test" );
            ok[ 0 ] &= ck( tp.getPhylogeny().getNumberOfExternalNodes() == 14, "the work is on the whole tree: "
                    + tp.getPhylogeny().getNumberOfExternalNodes() + " tips" );
            tp.getPhylogeny().getNode( "A/Perth/2014" ).setName( "A/Tokyo/2014" ); // a tip that was held back
            tp.setEdited( true );
        } );
        settle();
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = tpa[ 0 ];
            ok[ 0 ] &= eq( counts( tp ), "4 of 14", "after the work the tree is narrowed again" );
            ok[ 0 ] &= eq( shown( tp ), ASIA, "... to the search's tips" );
            mf.undo();
        } );
        settle();
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = tpa[ 0 ];
            ok[ 0 ] &= eq( counts( tp ), "4 of 14", "after Undo the tree is narrowed again" );
            ok[ 0 ] &= ck( ( tp.getFoundNodes0() != null ) && ( tp.getFoundNodes0().size() == 3 ),
                           "... and the hits are marked on the tree that came back: " + tp.getFoundNodes0() );
            ok[ 0 ] &= eq( shown( tp ), ASIA, "... to the search's tips" );
            final String all = tp.readWholeTree( () -> shown( tp ) );
            ok[ 0 ] &= ck( all.contains( "A/Perth/2014" ) && !all.contains( "Tokyo" ) && ( all.split( ", " ).length == 14 ),
                           "Undo gave back the whole tree as it was: " + all );
            mf.redo();
        } );
        settle();
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = tpa[ 0 ];
            ok[ 0 ] &= eq( counts( tp ), "4 of 14", "after Redo the tree is narrowed again" );
            final String all = tp.readWholeTree( () -> shown( tp ) );
            ok[ 0 ] &= ck( all.contains( "A/Tokyo/2014" ) && !all.contains( "Perth" ) && ( all.split( ", " ).length == 14 ),
                           "Redo gave back the whole tree as it was edited: " + all );
            mf.undo();
        } );
        settle();
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = tpa[ 0 ];
            ok[ 0 ] &= eq( counts( tp ), "4 of 14", "after the second Undo" );
            // re-rooting on a branch of the narrowed picture roots the WHOLE tree there, and the question before it
            // (nodes that state data, and what happens to their clades) is the whole tree's: the same as with
            // every tip shown
            final ControlPanel cp = mf.getMainPanel().getControlPanel();
            final String[] plain = { null };
            cp.setShowOnlyMatches( false );
            tp.setRerootDialogsForTest( why -> ok[ 0 ] &= ck( false, "re-rooting refused: " + why ), warning -> {
                plain[ 0 ] = warning;
                return false; // Cancel
            } );
            tp.reRoot( tp.getPhylogeny().getNode( "A/duck/Hunan/2011" ) );
            cp.setShowOnlyMatches( true );
            ok[ 0 ] &= ck( ( plain[ 0 ] != null ) && "4 of 14".equals( counts( tp ) ), "precondition: the question is asked, the tree narrowed: " + plain[ 0 ] );
            asked_plain[ 0 ] = plain[ 0 ];
            final String[] asked = asked_narrowed;
            tp.setRerootDialogsForTest( why -> ok[ 0 ] &= ck( false, "re-rooting refused: " + why ), warning -> {
                asked[ 0 ] = warning;
                return true;
            } );
            tp.reRoot( tp.getPhylogeny().getNode( "A/duck/Hunan/2011" ) );
        } );
        settle();
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = tpa[ 0 ];
            ok[ 0 ] &= eq( counts( tp ), "4 of 14", "after re-rooting: narrowed again" );
            ok[ 0 ] &= eq( shown( tp ), ASIA, "... to the search's tips" );
            final PhylogenyNode root = tp.getPhylogeny().getRoot();
            ok[ 0 ] &= ck( tp.readWholeTree( () -> root.getNumberOfDescendants() == 2 )
                    && tp.readWholeTree( () -> shown( tp ).split( ", " ).length == 14 ), "the whole tree is re-rooted, with every tip" );
            boolean duck_at_root = false;
            for( final PhylogenyNode kid : tp.readWholeTree( () -> new ArrayList<>( root.getDescendants() ) ) ) {
                duck_at_root |= "A/duck/Hunan/2011".equals( kid.getName() );
            }
            ok[ 0 ] &= ck( duck_at_root, "... on the branch that was clicked" );
            ok[ 0 ] &= eq( String.valueOf( asked_narrowed[ 0 ] ), String.valueOf( asked_plain[ 0 ] ), "the question before re-rooting is the whole tree's" );
            mf.undo();
        } );
        settle();
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = tpa[ 0 ];
            ok[ 0 ] &= eq( counts( tp ), "4 of 14", "after undoing the re-rooting" );
            // another tree put into the tab: the old one gets its tips back, the new one is narrowed by the searches
            final Phylogeny old = tp.getPhylogeny();
            final Phylogeny other = tp.readWholeTree( () -> old.copy() );
            tp.setTree( other );
            ok[ 0 ] &= ck( TipFilter.countTips( old ) == 14, "the tree that left the tab has every tip: " + TipFilter.countTips( old ) );
            replaced[ 0 ] = other;
        } );
        settle();
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = tpa[ 0 ];
            ok[ 0 ] &= ck( tp.getPhylogeny() == replaced[ 0 ], "precondition: the other tree is in the tab" );
            ok[ 0 ] &= eq( counts( tp ), "4 of 14", "the tree that came is narrowed by the searches" );
            ok[ 0 ] &= eq( shown( tp ), ASIA, "... to their tips" );
            // collapsing a clade of the narrowed picture folds it; the count of tips shown stays
            final PhylogenyNode inferred = tp.getPhylogeny().getNode( "inferred" );
            tp.collapse( inferred );
        } );
        settle();
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = tpa[ 0 ];
            ok[ 0 ] &= ck( tp.getPhylogeny().getNode( "inferred" ).isCollapse(), "a clade of the narrowed tree folds" );
            ok[ 0 ] &= eq( counts( tp ), "4 of 14", "a fold changes no number" );
            mf.getMainPanel().getControlPanel().setShowOnlyMatches( false );
            ok[ 0 ] &= ck( tp.getPhylogeny().getNode( "inferred" ).isCollapse() && ( tp.getPhylogeny().getNumberOfExternalNodes() == 14 ),
                           "every tip again, the fold kept" );
        } );
        close( mf );
        return ok[ 0 ];
    }

    // ---- views ------------------------------------------------------------------------------------------------

    private static boolean views() throws Exception {
        final boolean[] ok = { true };
        final MainFrame mf = open( read( DEMO ) );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
            final ControlPanel cp = mf.getMainPanel().getControlPanel();
            search( cp, "Asia" );
            cp.setShowOnlyMatches( true );
            tp.subTree( tp.getPhylogeny().getNode( "inferred" ) );
            ok[ 0 ] &= ck( tp.isCurrentTreeIsSubtree(), "precondition: a subtree view" );
            ok[ 0 ] &= eq( counts( tp ), "3 of 6", "in a view: the view's tips the search speaks for, of the view's" );
            ok[ 0 ] &= eq( shown( tp ), "A/Hanoi/2011, A/isolate_17/2012, A/isolate_22/2013", "the view's tips" );
            tp.superTree();
            ok[ 0 ] &= ck( !tp.isCurrentTreeIsSubtree(), "back in the whole tree" );
            ok[ 0 ] &= eq( counts( tp ), "4 of 14", "the whole tree, narrowed" );
            ok[ 0 ] &= eq( shown( tp ), ASIA, "... to the search's tips" );
            cp.setShowOnlyMatches( false );
            ok[ 0 ] &= ck( tp.getPhylogeny().getNumberOfExternalNodes() == 14, "every tip, after a view" );
            // another tab: the switch is the window's, each tab is narrowed by the searches on its own tree
            AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { readQuietly( "forester/demo/color-branches.xml" ) }, "other", "",
                                           mf.getConfiguration(), mf.getMainPanel() );
            final TreePanel other = mf.getMainPanel().getCurrentTreePanel();
            ok[ 0 ] &= ck( other != tp, "precondition: a second tab" );
            search( cp, "Avian" );
            cp.setShowOnlyMatches( true );
            ok[ 0 ] &= eq( counts( other ), "4 of 14", "the second tab: its four birds" );
            mf.getMainPanel().getTabbedPane().setSelectedIndex( 0 );
            ok[ 0 ] &= ck( mf.getMainPanel().getCurrentTreePanel() == tp, "precondition: the first tab again" );
            ok[ 0 ] &= eq( counts( tp ), "3 of 14", "the first tab: its three birds" );
        } );
        close( mf );
        return ok[ 0 ];
    }

    private static Phylogeny readQuietly( final String path ) {
        try {
            return read( path );
        }
        catch ( final Exception e ) {
            throw new IllegalStateException( e );
        }
    }

    // ---- what the tree is -------------------------------------------------------------------------------------

    private static String refs( final List<PropertyColorScheme.VisCandidate> candidates ) {
        final StringBuilder sb = new StringBuilder();
        for( final PropertyColorScheme.VisCandidate c : candidates ) {
            sb.append( c._ref ).append( ' ' );
        }
        return sb.toString().trim();
    }

    /** What is asked of the TREE is asked of every tip: whether it may be re-rooted (a tip held back states the
     *  only branch event) and which fields it offers to color by. */
    private static boolean whatTheTreeIs() throws Exception {
        final boolean[] ok = { true };
        final Phylogeny demo = read( DEMO );
        demo.getNode( "A/Perth/2014" ).getNodeData().getProperties()
                .addProperty( new org.forester.phylogeny.data.Property( Rerooting.BRANCH_EVENT_REF, "S:N501Y", "", "xsd:string",
                                                                        org.forester.phylogeny.data.Property.AppliesTo.PARENT_BRANCH ) );
        final MainFrame mf = open( demo );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
            final ControlPanel cp = mf.getMainPanel().getControlPanel();
            final String whole = refs( tp.getVisualizationCandidates() );
            ok[ 0 ] &= eq( String.valueOf( tp.rerootRefusal() ), Rerooting.BRANCH_EVENTS, "precondition: a tree with an event is not re-rooted" );
            search( cp, "Asia" );
            cp.setShowOnlyMatches( true );
            ok[ 0 ] &= eq( counts( tp ), "4 of 14", "precondition: narrowed, the tip with the event held back" );
            ok[ 0 ] &= ck( !Rerooting.hasBranchEvents( tp.getPhylogeny() ), "precondition: no event among the tips shown" );
            ok[ 0 ] &= ck( tp.wholeTreeHasBranchEvents(), "the tree states an event, shown or not" );
            ok[ 0 ] &= eq( String.valueOf( tp.rerootRefusal() ), Rerooting.BRANCH_EVENTS, "... and is not re-rooted" );
            ok[ 0 ] &= ck( !refs( PropertyColorScheme.visualizationCandidates( tp.getPhylogeny() ) ).equals( whole ),
                           "precondition: the tips shown alone would offer other fields than " + whole );
            tp.rederiveVisualizationCandidates();
            ok[ 0 ] &= eq( refs( tp.getVisualizationCandidates() ), whole, "the fields to color by are the tree's" );
            ok[ 0 ] &= eq( counts( tp ), "4 of 14", "asking leaves the tree narrowed" );
        } );
        close( mf );
        return ok[ 0 ];
    }

    // ---- Time | Div -------------------------------------------------------------------------------------------

    /** Switching the lengths between time and divergence changes EVERY branch, also those of tips held back: the
     *  tree comes out as its twin does that had every tip shown. */
    private static boolean timeAndDivergence() throws Exception {
        final boolean[] ok = { true };
        final MainFrame narrowed = open( read( "forester/demo/beast-annotations.nex" ) );
        final MainFrame plain = open( read( "forester/demo/beast-annotations.nex" ) );
        final List<List<Double>> lengths = new ArrayList<>();
        final List<Double> in_time = new ArrayList<>();
        for( final MainFrame mf : new MainFrame[] { narrowed, plain } ) {
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                final ControlPanel cp = mf.getMainPanel().getControlPanel();
                ok[ 0 ] &= ck( tp.isBranchLengthToggleApplicable(), "precondition: Time | Div is offered" );
                if ( mf == narrowed ) {
                    for( final PhylogenyNodeIterator it = tp.getPhylogeny().iteratorPreorder(); it.hasNext(); ) {
                        in_time.add( it.next().getDistanceToParent() );
                    }
                    final List<PhylogenyNode> all = tp.getPhylogeny().getExternalNodes();
                    search( cp, all.get( 0 ).getName() + "," + all.get( all.size() / 2 ).getName() + "," + all.get( all.size() - 1 ).getName() );
                    cp.setShowOnlyMatches( true );
                    ok[ 0 ] &= ck( ( tp.tipFilterCounts() != null ) && ( tp.tipFilterCounts()[ 0 ] < tp.tipFilterCounts()[ 1 ] ),
                                   "precondition: tips are held back, " + counts( tp ) );
                }
                cp.userSelectBranchLengthsForTest( BranchLengthLayout.MODE.DIVERGENCE );
                ok[ 0 ] &= ck( tp.getBranchLengthMode() == BranchLengthLayout.MODE.DIVERGENCE, "precondition: divergence is shown" );
            } );
            settle();
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                if ( mf == narrowed ) {
                    ok[ 0 ] &= ck( tp.tipFilterCounts() != null, "after the switch of lengths the tree is narrowed again" );
                    // the switch fitted the view on every tip: the tips shown are fitted again
                    paint( mf, tp );
                    double top = Double.MAX_VALUE;
                    double bottom = -Double.MAX_VALUE;
                    for( final PhylogenyNodeIterator it = tp.getPhylogeny().iteratorPreorder(); it.hasNext(); ) {
                        final PhylogenyNode n = it.next();
                        if ( n.isExternal() ) {
                            top = Math.min( top, n.getYcoord() );
                            bottom = Math.max( bottom, n.getYcoord() );
                        }
                    }
                    ok[ 0 ] &= ck( ( tp.tipFilterCounts()[ 0 ] > 1 ) && ( ( bottom - top ) > ( tp.getVisibleRect().height * 0.5 ) ),
                                   "after the switch of lengths the " + tp.tipFilterCounts()[ 0 ] + " tips shown fill the window: " + ( bottom - top ) + " px of "
                                           + tp.getVisibleRect().height );
                    mf.getMainPanel().getControlPanel().setShowOnlyMatches( false );
                }
                final List<Double> l = new ArrayList<>();
                for( final PhylogenyNodeIterator it = tp.getPhylogeny().iteratorPreorder(); it.hasNext(); ) {
                    l.add( it.next().getDistanceToParent() );
                }
                lengths.add( l );
            } );
        }
        ok[ 0 ] &= ck( ( lengths.size() == 2 ) && ( lengths.get( 0 ).size() == in_time.size() ) && lengths.get( 0 ).equals( lengths.get( 1 ) ),
                       "in divergence every branch is as in the twin that showed every tip" );
        int changed = 0;
        for( int i = 0; i < Math.min( in_time.size(), lengths.get( 0 ).size() ); ++i ) {
            if ( !in_time.get( i ).equals( lengths.get( 0 ).get( i ) ) ) {
                ++changed;
            }
        }
        ok[ 0 ] &= ck( changed > ( in_time.size() / 2 ), "precondition: the switch changes the lengths, " + changed + " of " + in_time.size() );
        close( narrowed );
        close( plain );
        return ok[ 0 ];
    }

    // ---- Reset ------------------------------------------------------------------------------------------------

    private static boolean reset() throws Exception {
        final boolean[] ok = { true };
        final MainFrame mf = open( read( DEMO ) );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
            final ControlPanel cp = mf.getMainPanel().getControlPanel();
            search( cp, "Asia" );
            cp.setShowOnlyMatches( true );
            ok[ 0 ] &= eq( counts( tp ), "4 of 14", "precondition: narrowed" );
            mf.resetToDefaults();
        } );
        settle();
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
            final ControlPanel cp = mf.getMainPanel().getControlPanel();
            ok[ 0 ] &= ck( !cp.isShowOnlyMatches() && !mf.getOptions().isShowOnlyMatches(), "Reset switches it off" );
            ok[ 0 ] &= eq( counts( tp ), "all", "Reset shows every tip" );
            ok[ 0 ] &= ck( tp.getPhylogeny().getNumberOfExternalNodes() == 14, "fourteen tips after Reset" );
        } );
        close( mf );
        return ok[ 0 ];
    }

    // ---- the picture ------------------------------------------------------------------------------------------

    /** The tree with the tips not in {@code keep} cut away, every node on the way to one kept as it is. */
    private static Phylogeny pruned( final Phylogeny whole, final String keep ) {
        final Phylogeny p = whole.copy();
        final List<String> names = java.util.Arrays.asList( keep.split( ", " ) );
        prune( p.getRoot(), names );
        p.externalNodesHaveChanged();
        p.clearHashIdToNodeMap();
        p.recalculateNumberOfExternalDescendants( true );
        return p;
    }

    private static boolean prune( final PhylogenyNode n, final List<String> keep ) {
        if ( n.isExternal() ) {
            return keep.contains( n.getName() );
        }
        final List<PhylogenyNode> kids = new ArrayList<>( n.getDescendants() );
        n.getDescendants().clear();
        for( final PhylogenyNode kid : kids ) {
            if ( prune( kid, keep ) ) {
                n.getDescendants().add( kid );
            }
        }
        return !n.getDescendants().isEmpty();
    }

    private static List<double[]> places( final TreePanel tp ) {
        final List<double[]> out = new ArrayList<>();
        for( final PhylogenyNodeIterator it = tp.getPhylogeny().iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            out.add( new double[] { n.getXcoord(), n.getYcoord() } );
        }
        return out;
    }

    /** In every layout the narrowed tree is drawn as the pruned tree is: every node in the same place. */
    private static boolean fiveLayouts() throws Exception {
        final boolean[] ok = { true };
        final MainFrame filtered = open( read( DEMO ) );
        final MainFrame plain = open( pruned( read( DEMO ), ASIA ) );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = filtered.getMainPanel().getCurrentTreePanel();
            final ControlPanel cp = filtered.getMainPanel().getControlPanel();
            search( cp, "Asia" );
            cp.setShowOnlyMatches( true );
            cp.getSearchTextField0().setText( "" ); // (the hits' emphasis is no part of the comparison)
        } );
        for( final Object[] layout : LAYOUTS ) {
            final List<List<double[]>> got = new ArrayList<>();
            for( final MainFrame mf : new MainFrame[] { filtered, plain } ) {
                SwingUtilities.invokeAndWait( () -> {
                    final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                    tp.setPhylogenyGraphicsType( ( PHYLOGENY_GRAPHICS_TYPE ) layout[ 1 ] );
                    tp.setTreeOrientation( ( TREE_ORIENTATION ) layout[ 2 ] );
                    mf.getMainPanel().getControlPanel().showWhole();
                    paint( mf, tp );
                    got.add( places( tp ) );
                } );
            }
            final TreePanel a = filtered.getMainPanel().getCurrentTreePanel();
            final TreePanel b = plain.getMainPanel().getCurrentTreePanel();
            ok[ 0 ] &= eq( counts( a ), "4 of 14", "precondition (" + layout[ 0 ] + "): narrowed" );
            ok[ 0 ] &= ck( a.getSize().equals( b.getSize() ), "precondition (" + layout[ 0 ] + "): panels of one size, " + a.getSize() + " and "
                    + b.getSize() );
            ok[ 0 ] &= ck( ( got.get( 0 ).size() == got.get( 1 ).size() ) && ( got.get( 0 ).size() == 8 ),
                           "eight nodes with the four tips (the root, two forks, the node inferred) (" + layout[ 0 ] + "): " + got.get( 0 ).size() + " and " + got.get( 1 ).size() );
            double worst = 0;
            double spread = 0;
            for( int i = 0; i < Math.min( got.get( 0 ).size(), got.get( 1 ).size() ); ++i ) {
                worst = Math.max( worst, Math.abs( got.get( 0 ).get( i )[ 0 ] - got.get( 1 ).get( i )[ 0 ] ) );
                worst = Math.max( worst, Math.abs( got.get( 0 ).get( i )[ 1 ] - got.get( 1 ).get( i )[ 1 ] ) );
                spread = Math.max( spread, Math.abs( got.get( 0 ).get( i )[ 0 ] - got.get( 0 ).get( 0 )[ 0 ] )
                        + Math.abs( got.get( 0 ).get( i )[ 1 ] - got.get( 0 ).get( 0 )[ 1 ] ) );
            }
            ok[ 0 ] &= ck( spread > 100, "precondition (" + layout[ 0 ] + "): the tree is laid out, spread " + spread );
            ok[ 0 ] &= ck( worst < 0.01, "the narrowed tree is drawn as the pruned tree is (" + layout[ 0 ] + "): a node is " + worst + " px off" );
        }
        close( filtered );
        close( plain );
        return ok[ 0 ];
    }
}
