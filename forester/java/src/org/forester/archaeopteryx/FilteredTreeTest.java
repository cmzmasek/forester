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
import java.util.Arrays;
import java.util.HashSet;
import java.util.Set;
import java.util.TreeSet;

import javax.swing.JButton;
import javax.swing.SwingUtilities;

import org.forester.io.parsers.nhx.NHXParser;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.data.Property.AppliesTo;
import org.forester.phylogeny.factories.ParserBasedPhylogenyFactory;

/**
 * "Tree from Tips Shown": the name, the provenance sentence (the wording of Archaeopteryx.js, as literals),
 * the cut, and the button: greyed with its reason, and what a press opens.
 */
public final class FilteredTreeTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( ok ? "FilteredTree: OK." : "FilteredTree: FAILED." );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        try {
            boolean ok = words();
            ok &= cut();
            if ( !GraphicsEnvironment.isHeadless() ) {
                ok &= button();
            }
            return ok;
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
    }

    private static boolean words() {
        boolean ok = true;
        ok &= eq( FilteredTree.name( "mammals.xml", 12 ), "mammals_12tips", "a file suffix is dropped" );
        ok &= eq( FilteredTree.name( "mammals", 1 ), "mammals_1tip", "one tip" );
        ok &= eq( FilteredTree.name( null, 3 ), "tree_3tips", "no name" );
        ok &= eq( FilteredTree.name( "a.b.longsuffix", 2 ), "a.b.longsuffix_2tips", "a suffix of more than five characters stays" );
        final SearchMode[] modes = SearchMode.values();
        final String[] mode_words = { "contains", "starts with", "ends with", "whole word", "regex", "equals", "not equal", "less than",
                "at most", "greater than", "at least", "range" };
        ok &= ck( modes.length == mode_words.length, "precondition: twelve search modes, got " + modes.length );
        for( int i = 0; i < Math.min( modes.length, mode_words.length ); ++i ) {
            ok &= eq( FilteredTree.modeWord( modes[ i ] ), mode_words[ i ], "the word for " + modes[ i ] );
        }
        ok &= eq( FilteredTree.searchText( "region~CONTAINS~Asia~", false, false ), "\"Asia\" in region (contains)", "a text search" );
        ok &= eq( FilteredTree.searchText( "region~CONTAINS~ Asia ~", true, true ), "\"Asia\" in region (contains, case-sensitive, inverted)",
                  "trimmed, with both options" );
        ok &= eq( FilteredTree.searchText( "num_date~RANGE~2010~2012.5", false, false ), "\"2010\" to \"2012.5\" in num_date (range)", "a range" );
        ok &= eq( FilteredTree.searchText( "a%7Eb~REGEX~^x%25%7E$~", false, false ), "\"^x%~$\" in a~b (regex)", "the figure's escapes undone" );
        ok &= eq( FilteredTree.searchText( "", false, false ), "", "an empty box" );
        ok &= eq( FilteredTree.searchText( "region~CONTAINS~  ~", false, false ), "", "a box holding blanks" );
        ok &= eq( FilteredTree.searchText( "region~SOUNDS_LIKE~x~", false, false ), "", "a mode nobody knows" );
        ok &= eq( FilteredTree.searchText( null, false, false ), "", "no box" );
        final String a = "region~CONTAINS~Asia~";
        final String b = "host~EQ~3~";
        ok &= eq( FilteredTree.description( new String[] { a, "", "independent", "false", "false" }, 12, "mammals", 40 ),
                  "Kept the 12 tips shown by the search for \"Asia\" in region (contains) in tree named \"mammals\" with 40 tips.", "one search" );
        ok &= eq( FilteredTree.description( new String[] { "", b, "and", "false", "false" }, 1, null, 1 ),
                  "Kept the 1 tip shown by the search for \"3\" in host (equals) in tree named \"tree\" with 1 tip.", "box B alone, singulars" );
        ok &= eq( FilteredTree.description( new String[] { a, b, "and", "false", "false" }, 2, "m", 9 ),
                  "Kept the 2 tips shown by the searches for \"Asia\" in region (contains) AND \"3\" in host (equals) in tree named \"m\" with 9 tips.",
                  "A AND B" );
        ok &= eq( FilteredTree.description( new String[] { a, b, "or", "true", "false" }, 2, "m", 9 ),
                  "Kept the 2 tips shown by the searches for \"Asia\" in region (contains, case-sensitive) OR \"3\" in host (equals, case-sensitive)"
                          + " in tree named \"m\" with 9 tips.",
                  "A OR B, match case on both" );
        ok &= eq( FilteredTree.description( new String[] { a, b, "independent", "false", "true" }, 2, "m", 9 ),
                  "Kept the 2 tips shown by the searches for \"Asia\" in region (contains, inverted) and for \"3\" in host (equals, inverted)"
                          + " in tree named \"m\" with 9 tips.",
                  "independent, inverse" );
        ok &= eq( FilteredTree.description( null, 2, "m", 9 ), "Kept the 2 tips shown by a search in tree named \"m\" with 9 tips.", "nothing known" );
        return ok;
    }

    private static Phylogeny tree() throws Exception {
        final Phylogeny p = ParserBasedPhylogenyFactory.getInstance()
                .create( "(((a1:1,a2:2)x:3,a3:4)y:5,((b1:1,b2:2)z:6,c1:7)w:8,d1:9)r:0.5", new NHXParser() )[ 0 ];
        p.setRooted( true );
        final String[][] regions = { { "a1", "Asia" }, { "a2", "Asia" }, { "a3", "Asia" }, { "b1", "Europe" }, { "b2", "Europe" },
                { "c1", "Africa" }, { "d1", "Asia" } };
        for( final String[] r : regions ) {
            final PhylogenyNode n = p.getNode( r[ 0 ] );
            n.getNodeData().setProperties( new PropertiesList() );
            n.getNodeData().getProperties().addProperty( new Property( "data:region", r[ 1 ], "", "xsd:string", AppliesTo.NODE ) );
        }
        p.getNode( "z" ).getNodeData().setProperties( new PropertiesList() );
        p.getNode( "z" ).getNodeData().getProperties()
                .addProperty( new Property( "aptx:branch_event", "A1G", "", "xsd:string", AppliesTo.PARENT_BRANCH ) );
        return p;
    }

    private static Set<Long> ids( final Phylogeny p, final String... names ) {
        final Set<Long> ids = new HashSet<>();
        for( final String n : names ) {
            ids.add( p.getNode( n ).getId() );
        }
        return ids;
    }

    private static TreeSet<String> tips( final Phylogeny p ) {
        final TreeSet<String> names = new TreeSet<>();
        for( final PhylogenyNode n : p.getExternalNodes() ) {
            names.add( n.getName() );
        }
        return names;
    }

    private static boolean cut() throws Exception {
        boolean ok = true;
        final Phylogeny whole = tree();
        final String before = whole.toNewHampshire();
        final Phylogeny c = FilteredTree.cut( whole, ids( whole, "a1", "a3", "b1", "d1" ) );
        ok &= eq( tips( c ).toString(), "[a1, a3, b1, d1]", "the tips kept" );
        ok &= eq( whole.toNewHampshire(), before, "the tree cut from is as it was" );
        ok &= ck( c.getRoot() != whole.getRoot(), "a copy, never the tree itself" );
        // x gave way to a1 (1 + 3); w and z gave way to b1 (1 + 6 + 8); y and the root stay
        ok &= ck( c.getNode( "a1" ).getDistanceToParent() == 4.0, "a clade left with one branch: the lengths summed, got "
                + c.getNode( "a1" ).getDistanceToParent() );
        ok &= ck( c.getNode( "b1" ).getDistanceToParent() == 15.0, "two nodes merged away: 1 + 6 + 8, got " + c.getNode( "b1" ).getDistanceToParent() );
        ok &= ck( c.getNode( "a1" ).getParent().getName().equals( "y" ) && ( c.getNode( "y" ).getDistanceToParent() == 5.0 ),
                  "a node that keeps two children stays, its length its own" );
        ok &= ck( c.getRoot().getDistanceToParent() == 0.5, "the root keeps its own length, got " + c.getRoot().getDistanceToParent() );
        ok &= ck( String.valueOf( c.getNode( "b1" ).getNodeData().getProperties() ).contains( "A1G" ),
                  "a merged node's branch event is handed down to the tip" );
        ok &= eq( c.getNode( "a1" ).getNodeData().getProperties().getProperties( "data:region" ).get( 0 ).getValue(), "Asia", "the data comes along" );
        // every tip kept: the same tree
        ok &= eq( FilteredTree.cut( whole, ids( whole, "a1", "a2", "a3", "b1", "b2", "c1", "d1" ) ).toNewHampshire(), before, "every tip kept" );
        // one tip kept, from deep inside: a tree of one tip
        final Phylogeny one = FilteredTree.cut( whole, ids( whole, "b2" ) );
        ok &= ck( ( one.getNumberOfExternalNodes() == 1 ) && tips( one ).contains( "b2" ), "one tip kept" );
        boolean refused = false;
        try {
            FilteredTree.cut( whole, new HashSet<Long>() );
        }
        catch ( final IllegalArgumentException e ) {
            refused = true;
        }
        ok &= ck( refused, "no tip kept is refused" );
        ok &= eq( whole.toNewHampshire(), before, "and the tree is still as it was" );
        return ok;
    }

    private static final int[] WIDTH_WITHOUT = { -1 };

    private static boolean button() throws Exception {
        final boolean[] ok = { true };
        final Phylogeny phy = tree();
        phy.setName( "regions.xml" ); // (the tab takes the tree's name: a suffix to drop)
        phy.setDescription( "Seven tips." );
        final MainFrame[] mf = new MainFrame[ 1 ];
        SwingUtilities.invokeAndWait( () -> {
            mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] {}, new Configuration(), "tips shown" );
            AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { phy }, "regions.xml", "", mf[ 0 ].getConfiguration(), mf[ 0 ].getMainPanel() );
            mf[ 0 ]._window.setSize( 1200, 800 );
            mf[ 0 ]._window.validate();
        } );
        SwingUtilities.invokeAndWait( () -> { // the panel's width with the button taken out of the layout
            final ControlPanel cp = mf[ 0 ].getMainPanel().getControlPanel();
            final JButton b = cp.tipsShownTreeButtonForTest();
            if ( b != null ) {
                b.setVisible( false );
                cp.invalidate();
                WIDTH_WITHOUT[ 0 ] = cp.getPreferredSize().width;
                b.setVisible( true );
                cp.invalidate();
                mf[ 0 ]._window.validate();
            }
        } );
        try {
            SwingUtilities.invokeAndWait( () -> {
                final MainPanel mp = mf[ 0 ].getMainPanel();
                final ControlPanel cp = mp.getControlPanel();
                final TreePanel tp = mp.getCurrentTreePanel();
                final JButton b = cp.tipsShownTreeButtonForTest();
                ok[ 0 ] &= ck( ( b != null ) && "Tree from Tips Shown".equals( b.getText() ), "the button, by its label" );
                ok[ 0 ] &= ck( ( b != null ) && ( cp.getPreferredSize().width == WIDTH_WITHOUT[ 0 ] ),
                               "the button does not widen the control panel: " + cp.getPreferredSize().width + " against " + WIDTH_WITHOUT[ 0 ]
                                       + " without it" );
                if ( b != null ) {
                    final java.awt.FontMetrics fm = b.getFontMetrics( b.getFont() );
                    final java.awt.Insets in = b.getInsets();
                    ok[ 0 ] &= ck( ( fm.stringWidth( b.getText() ) + in.left + in.right ) <= b.getWidth(),
                                   "and its label fits it: " + ( fm.stringWidth( b.getText() ) + in.left + in.right ) + " in " + b.getWidth() );
                }
                if ( b == null ) {
                    return;
                }
                ok[ 0 ] &= ck( !b.isEnabled() && ControlPanel.TIPS_SHOWN_TREE_NO_FILTER.equals( b.getToolTipText() ),
                               "no filter: greyed, and says to tick Show Only Matches: " + b.getToolTipText() );
                ( ( MainFrameApplication ) mf[ 0 ] ).createTreeFromTipsShown();
                ok[ 0 ] &= ck( mp.getTabbedPane().getTabCount() == 1, "while greyed, the action opens nothing" );
                ok[ 0 ] &= ck( cp.setSearchBox( true, cp.searchFieldForProperty( "data:region" ).label(), SearchMode.CONTAINS, "Asia", null ),
                               "precondition: Search A set to the region" );
                cp.showOnlyBySearch( true );
                ok[ 0 ] &= ck( Arrays.equals( new int[] { 4, 7 }, tp.tipFilterCounts() ), "precondition: 4 of 7 tips shown, got "
                        + Arrays.toString( tp.tipFilterCounts() ) );
                ok[ 0 ] &= ck( b.isEnabled() && ControlPanel.TIPS_SHOWN_TREE_TIP.equals( b.getToolTipText() ), "tips held back: offered" );
                // a subtree view whose tips all match holds nothing back: greyed as without a filter
                tp.subTree( tp.getPhylogeny().getNode( "y" ) );
                ok[ 0 ] &= ck( tp.isCurrentTreeIsSubtree() && !tp.isTipFilterOn(), "precondition: a view of three Asia tips, none held back" );
                ok[ 0 ] &= ck( !b.isEnabled() && ControlPanel.TIPS_SHOWN_TREE_NO_FILTER.equals( b.getToolTipText() ),
                               "a view that holds no tip back: greyed: " + b.getToolTipText() );
                tp.superTree();
                // a subtree view that holds a tip back: refused, with its own reason
                cp.setSearchBox( true, cp.searchFieldForProperty( "data:region" ).label(), SearchMode.CONTAINS, "Europe", null );
                cp.showOnlyBySearch( true );
                tp.subTree( tp.getPhylogeny().getNode( "w" ) );
                ok[ 0 ] &= ck( tp.isCurrentTreeIsSubtree() && Arrays.equals( new int[] { 2, 3 }, tp.tipFilterCounts() ),
                               "precondition: a view showing 2 of its 3 tips, got " + Arrays.toString( tp.tipFilterCounts() ) );
                ok[ 0 ] &= ck( !b.isEnabled() && ControlPanel.TIPS_SHOWN_TREE_IN_VIEW.equals( b.getToolTipText() ),
                               "in a subtree view: greyed, and says to return: " + b.getToolTipText() );
                ( ( MainFrameApplication ) mf[ 0 ] ).createTreeFromTipsShown();
                ok[ 0 ] &= ck( mp.getTabbedPane().getTabCount() == 1, "in a view, the action opens nothing" );
                tp.superTree();
                ok[ 0 ] &= ck( !tp.isCurrentTreeIsSubtree(), "precondition: the whole tree again" );
                cp.setSearchBox( true, cp.searchFieldForProperty( "data:region" ).label(), SearchMode.CONTAINS, "Asia", null );
                cp.showOnlyBySearch( true );
                ok[ 0 ] &= ck( b.isEnabled() && Arrays.equals( new int[] { 4, 7 }, tp.tipFilterCounts() ), "back in the whole tree: offered again" );
                final String whole_before = tp.readWholeTree( () -> tp.getPhylogeny().toNewHampshire() );
                b.doClick();
                ok[ 0 ] &= ck( mp.getTabbedPane().getTabCount() == 2, "a press opens a second tab, got " + mp.getTabbedPane().getTabCount() );
                if ( mp.getTabbedPane().getTabCount() != 2 ) {
                    return;
                }
                final TreePanel made = mp.getCurrentTreePanel();
                ok[ 0 ] &= ck( made != tp, "and it is the tab in front" );
                final Phylogeny cut = made.readWholeTree( () -> made.getPhylogeny() );
                ok[ 0 ] &= eq( made.readWholeTree( () -> tips( cut ).toString() ), "[a1, a2, a3, d1]", "its tips are the tips that were shown" );
                ok[ 0 ] &= eq( cut.getName(), "regions_4tips", "its name: the tab's title without the suffix, and the count" );
                ok[ 0 ] &= eq( cut.getDescription(),
                               "Seven tips. Kept the 4 tips shown by the search for \"Asia\" in " + cp.searchFieldForProperty( "data:region" ).label()
                                       + " (contains) in tree named \"regions\" with 7 tips.",
                               "its description: the parent's, then the provenance" );
                ok[ 0 ] &= ck( made.isEdited(), "the new tab counts as unsaved" );
                ok[ 0 ] &= ck( ( made.getPhylogeny().getNumberOfExternalNodes() == 4 ) && ( made.tipFilterCounts() == null ),
                               "the new tab shows all its four tips (the window's search holds none of them back): "
                                       + Arrays.toString( made.tipFilterCounts() ) );
                ok[ 0 ] &= ck( !b.isEnabled() && ControlPanel.TIPS_SHOWN_TREE_NO_FILTER.equals( b.getToolTipText() ),
                               "and there the button is greyed: nothing is held back" );
                mp.getTabbedPane().setSelectedIndex( 0 );
                ok[ 0 ] &= ck( ( mp.getCurrentTreePanel() == tp ) && b.isEnabled(), "back on the first tab it is offered again" );
                ok[ 0 ] &= eq( tp.readWholeTree( () -> tp.getPhylogeny().toNewHampshire() ), whole_before, "the tree it was cut from is as it was" );
                ok[ 0 ] &= ck( Arrays.equals( new int[] { 4, 7 }, tp.tipFilterCounts() ), "and so is its filter: " + Arrays.toString( tp.tipFilterCounts() ) );
            } );
        }
        finally {
            SwingUtilities.invokeAndWait( () -> mf[ 0 ]._window.dispose() );
        }
        return ok[ 0 ];
    }

    private static boolean eq( final Object got, final Object want, final String what ) {
        final boolean b = ( got == null ) ? ( want == null ) : got.equals( want );
        if ( !b ) {
            System.out.println( "FilteredTreeTest FAILED: " + what + ": got \"" + got + "\", want \"" + want + "\"" );
        }
        return b;
    }

    private static boolean ck( final boolean b, final String what ) {
        if ( !b ) {
            System.out.println( "FilteredTreeTest FAILED: " + what );
        }
        return b;
    }
}
