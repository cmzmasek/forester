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

import java.awt.Color;
import java.awt.Graphics2D;
import java.awt.GraphicsEnvironment;
import java.awt.Point;
import java.awt.Rectangle;
import java.awt.Window;
import java.awt.event.MouseEvent;
import java.awt.image.BufferedImage;
import java.io.File;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.List;
import java.util.TreeSet;

import javax.swing.JDialog;
import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.data.Property.AppliesTo;
import org.forester.phylogeny.data.Taxonomy;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;

/**
 * The hands on Show Only Matches, as Archaeopteryx.js has them: the Color-by legend keeps the rows the filter took
 * out (dimmed, on screen only); a click on a row's count shows only that row's tips; the From / To date sliders; the
 * switch and its searches in the saved figure; the chip on a legend moved by hand.
 */
public final class ShowOnlyShortcutsTest {

    private static final String DEMO   = "forester/demo/show-only-matches.xml";
    private static final String REGION = "data:region";
    private static final String DATE   = "data:num_date";

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( ok ? "ShowOnlyShortcuts: OK." : "ShowOnlyShortcuts: FAILED." );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        try {
            if ( GraphicsEnvironment.isHeadless() ) {
                return true;
            }
            boolean ok = numbers();
            ok &= dimmedRows();
            ok &= countClick();
            ok &= spellings();
            ok &= dateSliders();
            ok &= figure();
            ok &= chipOnTheHeadLegend();
            return ok;
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
    }

    private static boolean ck( final boolean b, final String what ) {
        if ( !b ) {
            System.out.println( "ShowOnlyShortcutsTest FAILED: " + what );
        }
        return b;
    }

    private static boolean eq( final Object got, final Object want, final String what ) {
        return ck( String.valueOf( want ).equals( String.valueOf( got ) ), what + ": got \"" + got + "\", expected \"" + want + "\"" );
    }

    private static MainFrame open( final Phylogeny phy ) throws Exception {
        final MainFrame[] mf = new MainFrame[ 1 ];
        SwingUtilities.invokeAndWait( () -> {
            mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] {}, new Configuration(), "show only shortcuts" );
            AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { phy }, "show only shortcuts", "", mf[ 0 ].getConfiguration(),
                                           mf[ 0 ].getMainPanel() );
            mf[ 0 ]._window.setSize( 1300, 850 );
            mf[ 0 ]._window.validate();
        } );
        return mf[ 0 ];
    }

    private static void close( final MainFrame mf ) throws Exception {
        SwingUtilities.invokeAndWait( () -> mf._window.dispose() );
    }

    private static Phylogeny read( final String path ) throws Exception {
        return FigureRenderer.readTrees( new File( System.getProperty( "user.dir" ), path ) )[ 0 ];
    }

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

    private static BufferedImage paint( final TreePanel tp ) {
        tp.paintImmediately( 0, 0, tp.getWidth(), tp.getHeight() );
        final BufferedImage img = new BufferedImage( tp.getWidth(), tp.getHeight(), BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = img.createGraphics();
        tp.printAll( g );
        g.dispose();
        return img;
    }

    private static MouseEvent click( final TreePanel tp, final Rectangle r ) {
        return new MouseEvent( tp, MouseEvent.MOUSE_CLICKED, System.currentTimeMillis(), 0, r.x + ( r.width / 2 ),
                               r.y + ( r.height / 2 ), 1, false, MouseEvent.BUTTON1 );
    }

    private static TreePanel.LegendHit hit( final TreePanel tp, final String label, final boolean count ) {
        for( final TreePanel.LegendHit h : tp.legendHitsForTest() ) {
            if ( h.label.equals( label ) && ( h.count == count ) ) {
                return h;
            }
        }
        return null;
    }

    private static String hits( final TreePanel tp, final boolean count ) {
        final List<String> out = new ArrayList<>();
        for( final TreePanel.LegendHit h : tp.legendHitsForTest() ) {
            if ( h.count == count ) {
                out.add( h.label );
            }
        }
        return String.join( ", ", out );
    }

    private static void setProperty( final PhylogenyNode n, final String ref, final String value, final String type ) {
        drop( n, ref );
        n.getNodeData().getProperties().addProperty( new Property( ref, value, "", type, AppliesTo.NODE ) );
    }

    /** A node's properties without those of {@code ref}: a new list, as an editor writes one. */
    private static void drop( final PhylogenyNode n, final String ref ) {
        final org.forester.phylogeny.data.PropertiesList kept = new org.forester.phylogeny.data.PropertiesList();
        if ( n.getNodeData().getProperties() != null ) {
            for( final Property p : n.getNodeData().getProperties().getProperties() ) {
                if ( !p.getRef().equals( ref ) ) {
                    kept.addProperty( p );
                }
            }
        }
        n.getNodeData().setProperties( kept );
    }

    // ---- numbers and dates as the JavaScript side writes them -------------------------------------------------

    private static boolean numbers() {
        boolean ok = eq( ControlPanel.sixDecimals( 2012.140175 ), "2012.140175", "six decimals" );
        ok &= eq( ControlPanel.sixDecimals( 2014.0 ), "2014", "no trailing zeros" );
        ok &= eq( ControlPanel.sixDecimals( 2009.2500004 ), "2009.25", "rounded to six" );
        ok &= eq( ControlPanel.sixDecimals( 0.0000026 ), "0.000003", "half up, plain" );
        ok &= eq( ControlPanel.sixDecimals( 0.0000001 ), "0", "nothing left" );
        ok &= eq( ControlPanel.sixDecimals( -1.5 ), "-1.5", "negative" );
        ok &= eq( ControlPanel.decimalYearToIsoDate( 2020.0 ), "2020-01-01", "the year's first day" );
        ok &= eq( ControlPanel.decimalYearToIsoDate( 2020.999 ), "2020-12-31", "a leap year's last day" );
        ok &= eq( ControlPanel.decimalYearToIsoDate( 2019.5 ), "2019-07-02", "the middle of a year" );
        ok &= eq( ControlPanel.decimalYearToIsoDate( 2009.25 ), "2009-04-02", "2009.25" );
        ok &= eq( ControlPanel.decimalYearToIsoDate( 2018.90 ), "2018-11-25", "2018.90" );
        ok &= eq( ControlPanel.decimalYearToIsoDate( 2020.1626 ), "2020-02-29", "a leap day" );
        return ok;
    }

    // ---- the rows the filter took out --------------------------------------------------------------------------

    private static boolean dimmedRows() throws Exception {
        final boolean[] ok = { true };
        // the colours a value has without the filter: a tree first seen through the filter must deal the same
        final java.util.Map<String, Color> plain = new java.util.HashMap<>();
        final MainFrame first = open( read( DEMO ) );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = first.getMainPanel().getCurrentTreePanel();
            tp.setColorByPropertyRef( REGION );
            paint( tp );
            plain.putAll( tp.getPropertyColorScheme().getValueColors() );
            ok[ 0 ] &= eq( tp.filteredOutLegendRows().keySet().toString(), "[]", "without the filter no row is taken out" );
            ok[ 0 ] &= eq( hits( tp, false ), "", "... and none is dimmed for it" );
        } );
        close( first );
        ok[ 0 ] &= eq( new TreeSet<>( plain.keySet() ).toString(), "[Africa, America, Asia, Europe, Oceania]", "the demo's regions" );
        final MainFrame mf = open( read( DEMO ) );
        final boolean[] dialog = { false };
        final javax.swing.Timer guard = new javax.swing.Timer( 150, e -> {
            for( final Window w : Window.getWindows() ) {
                if ( ( w instanceof JDialog ) && w.isShowing() ) {
                    dialog[ 0 ] = true;
                    w.dispose();
                }
            }
        } );
        guard.start();
        try {
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                final ControlPanel cp = mf.getMainPanel().getControlPanel();
                search( cp, "Asia" );
                cp.setShowOnlyMatches( true ); // the filter BEFORE the field is ever coloured
                tp.setColorByPropertyRef( REGION );
                final BufferedImage img = paint( tp );
                ok[ 0 ] &= eq( counts( tp ), "4 of 14", "precondition: Asia shows four tips" );
                ok[ 0 ] &= eq( tp.getPropertyColorScheme().getValueCounts().toString(), "{Asia=2}", "the rows shown count the tips shown" );
                // over all 14 tips: America 4, Europe 3, Asia 2, Africa 1, Oceania 1 -- most tips first, then by name
                ok[ 0 ] &= eq( tp.filteredOutLegendRows().toString(), "{America=4, Europe=3, Africa=1, Oceania=1}",
                               "the rows the filter took out, with the count they have over every tip" );
                ok[ 0 ] &= eq( hits( tp, false ), "America, Europe, Africa, Oceania", "they stand in the legend, after the rows shown" );
                final TreePanel.LegendHit america = hit( tp, "America", false );
                ok[ 0 ] &= ck( ( america != null ) && TreePanel.NOT_AMONG_TIPS_SHOWN.equals( america.hover ), "the hover of such a row" );
                if ( america != null ) {
                    final MouseEvent over = new MouseEvent( tp, MouseEvent.MOUSE_MOVED, 0, 0, america.bounds.x + 3,
                                                            america.bounds.y + ( america.bounds.height / 2 ), 0, false );
                    ok[ 0 ] &= eq( tp.getToolTipText( over ), "Not among the tips shown", "the hover, as the panel answers it" );
                    // dimmed: the swatch is the value's own colour gone most of the way to the background
                    final Color want = plain.get( "America" );
                    final Color got = new Color( img.getRGB( america.bounds.x + 4, america.bounds.y + ( america.bounds.height / 2 ) + 1 ) );
                    final Color bg = tp.getBackground();
                    final double to_own = dist( got, want );
                    final double to_bg = dist( got, bg );
                    ok[ 0 ] &= ck( ( to_own > 20 ) && ( to_bg < to_own ) && ( to_bg > 5 ),
                                   "the row's swatch is dimmed: " + got + " between " + want + " and " + bg );
                    // ... of the colour the value has without the filter (the same hue: nearer to it than to any other row's)
                    for( final String other : plain.keySet() ) {
                        if ( !other.equals( "America" ) ) {
                            ok[ 0 ] &= ck( hueGap( got, bg, want ) < hueGap( got, bg, plain.get( other ) ),
                                           "the dimmed America is America's colour, not " + other + "'s" );
                        }
                    }
                }
                // a value first seen through the filter has the colour it has without it
                ok[ 0 ] &= eq( tp.getPropertyColorScheme().getValueColors().get( "Asia" ), plain.get( "Asia" ), "Asia's colour, filter or not" );
                // no mark on screen to recolour: a click on such a row opens nothing
                if ( america != null ) {
                    final Rectangle name = new Rectangle( america.bounds.x, america.bounds.y, 12, america.bounds.height );
                    tp.handleLegendClick( click( tp, name ) );
                }
                // a picture lists what it shows
                final BufferedImage screen = new BufferedImage( 400, 400, BufferedImage.TYPE_INT_RGB );
                final BufferedImage file = new BufferedImage( 400, 400, BufferedImage.TYPE_INT_RGB );
                final int rows_screen = legendHeight( tp, screen, true );
                final int rows_file = legendHeight( tp, file, false );
                ok[ 0 ] &= ck( ( rows_file > 0 ) && ( rows_screen >= ( rows_file + 30 ) ),
                               "a picture's legend leaves the rows out: " + rows_file + " px against " + rows_screen + " on screen" );
                // the filter off: every row is a row shown again
                cp.setShowOnlyMatches( false );
                paint( tp );
                ok[ 0 ] &= eq( tp.filteredOutLegendRows().toString(), "{}", "the filter off: no row is taken out" );
                ok[ 0 ] &= eq( hits( tp, false ), "", "... nor dimmed" );
                ok[ 0 ] &= ck( new java.util.HashMap<>( tp.getPropertyColorScheme().getValueColors() ).equals( plain ),
                               "the colours are those of a tree never filtered: " + tp.getPropertyColorScheme().getValueColors() + " against " + plain );
            } );
            Thread.sleep( 500 );
            ok[ 0 ] &= ck( !dialog[ 0 ], "a click on a row the filter took out opens no colour window" );
            // ... while a row shown is recoloured as ever (the guard above closes the window it opens)
            SwingUtilities.invokeLater( () -> {
                final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                final TreePanel.LegendHit asia = hit( tp, "Asia", true );
                if ( asia != null ) {
                    tp.handleLegendClick( click( tp, new Rectangle( asia.bounds.x - 40, asia.bounds.y, 6, asia.bounds.height ) ) );
                }
            } );
            Thread.sleep( 900 );
            SwingUtilities.invokeAndWait( () -> {
            } );
            ok[ 0 ] &= ck( dialog[ 0 ], "precondition: a click on a shown row's name opens the colour window" );
        }
        finally {
            guard.stop();
            close( mf );
        }
        return ok[ 0 ];
    }

    private static double dist( final Color a, final Color b ) {
        return Math.abs( a.getRed() - b.getRed() ) + Math.abs( a.getGreen() - b.getGreen() ) + Math.abs( a.getBlue() - b.getBlue() );
    }

    /** How far {@code got} is from the line from {@code bg} to {@code own}: a colour blended towards the background lies on it. */
    private static double hueGap( final Color got, final Color bg, final Color own ) {
        final double[] d = { own.getRed() - bg.getRed(), own.getGreen() - bg.getGreen(), own.getBlue() - bg.getBlue() };
        final double[] p = { got.getRed() - bg.getRed(), got.getGreen() - bg.getGreen(), got.getBlue() - bg.getBlue() };
        final double dd = ( d[ 0 ] * d[ 0 ] ) + ( d[ 1 ] * d[ 1 ] ) + ( d[ 2 ] * d[ 2 ] );
        final double t = ( dd == 0 ) ? 0 : ( ( ( p[ 0 ] * d[ 0 ] ) + ( p[ 1 ] * d[ 1 ] ) + ( p[ 2 ] * d[ 2 ] ) ) / dd );
        return Math.sqrt( Math.pow( p[ 0 ] - ( t * d[ 0 ] ), 2 ) + Math.pow( p[ 1 ] - ( t * d[ 1 ] ), 2 ) + Math.pow( p[ 2 ] - ( t * d[ 2 ] ), 2 ) );
    }

    /** The height of the ink the Color-by legend leaves in {@code img}, drawn as on screen or as into a file. */
    private static int legendHeight( final TreePanel tp, final BufferedImage img, final boolean screen ) {
        final Graphics2D g = img.createGraphics();
        g.setColor( tp.getBackground() );
        g.fillRect( 0, 0, img.getWidth(), img.getHeight() );
        tp.drawLegendForTest( g, new Rectangle( 0, 0, img.getWidth(), img.getHeight() ), screen );
        g.dispose();
        final int bg = tp.getBackground().getRGB();
        int top = -1;
        int bottom = -1;
        for( int y = 0; y < img.getHeight(); ++y ) {
            for( int x = 0; x < img.getWidth(); ++x ) {
                if ( img.getRGB( x, y ) != bg ) {
                    if ( top < 0 ) {
                        top = y;
                    }
                    bottom = y;
                    break;
                }
            }
        }
        return ( top < 0 ) ? 0 : ( bottom - top );
    }

    // ---- a click on a row's count -----------------------------------------------------------------------------

    private static boolean countClick() throws Exception {
        final boolean[] ok = { true };
        final Phylogeny phy = read( DEMO );
        int i = 0;
        for( final PhylogenyNode tip : phy.getExternalNodes() ) {
            setProperty( tip, "data:segment", Integer.toString( 1 + ( i++ % 3 ) ), "xsd:integer" ); // 1 2 3 1 2 3 ...
            final Taxonomy t = new Taxonomy();
            t.setTaxonomyCode( ( i % 2 ) == 0 ? "FLUAV" : "FLUBV" );
            tip.getNodeData().addTaxonomy( t );
        }
        final MainFrame mf = open( phy );
        try {
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                final ControlPanel cp = mf.getMainPanel().getControlPanel();
                tp.setColorByPropertyRef( REGION );
                paint( tp );
                ok[ 0 ] &= eq( new TreeSet<>( java.util.Arrays.asList( hits( tp, true ).split( ", " ) ) ).toString(),
                               "[Africa, America, Asia, Europe, Oceania]", "every row's count can be clicked" );
                TreePanel.LegendHit h = hit( tp, "America", true );
                ok[ 0 ] &= ck( h != null, "America's count" );
                if ( h == null ) {
                    return;
                }
                ok[ 0 ] &= eq( h.hover, "Show only the 4 tips with \"America\"", "the count's hover" );
                ok[ 0 ] &= eq( hit( tp, "Africa", true ).hover, "Show only the tip with \"Africa\"", "one tip" );
                ok[ 0 ] &= eq( tp.getToolTipText( new MouseEvent( tp, MouseEvent.MOUSE_MOVED, 0, 0, (int) h.bounds.getCenterX(),
                                                                  (int) h.bounds.getCenterY(), 0, false ) ),
                               "Show only the 4 tips with \"America\"", "the hover, as the panel answers it" );
                // Inverse would show the opposite: it is unticked
                cp.setSearchInverseForTest( true );
                tp.handleLegendClick( click( tp, h.bounds ) );
                ok[ 0 ] &= ck( cp.isShowOnlyMatches(), "the click ticks Show Only Matches" );
                ok[ 0 ] &= ck( !mf.getOptions().isInverseSearchResult(), "... and unticks Inverse" );
                ok[ 0 ] &= eq( cp.getSearchTextField0().getText(), "^\\s*America\\s*$", "Search A asks for the row, whole value" );
                ok[ 0 ] &= eq( cp.searchBoxForTest( true ), "data:region | regex", "... in the row's field, as a regular expression" );
                ok[ 0 ] &= eq( shown( tp ), "A/Kansas/2017, A/Mexico/2009, A/swine/Iowa/2009, A/swine/Ohio/2009", "only America's tips" );
                paint( tp );
                // from one value to the next: a dimmed row's count is clicked too. Its count is the whole view's
                h = hit( tp, "Europe", true );
                ok[ 0 ] &= ck( ( h != null ) && ( hit( tp, "Europe", false ) != null ), "Europe is a dimmed row with a count to click" );
                if ( h == null ) {
                    return;
                }
                ok[ 0 ] &= eq( h.hover, "Show only the 3 tips with \"Europe\"", "a dimmed row's count hover" );
                tp.handleLegendClick( click( tp, h.bounds ) );
                ok[ 0 ] &= eq( shown( tp ), "A/Paris/2012, A/Rome/2014, A/goose/Berlin/2013, A/isolate_31/2014",
                               "Europe: three tips state it, and the one without a region under the node that does" );
                // the other box asks something that can match: the two narrow each other, from "independent" ...
                cp.getSearchTextField1().setText( "Avian" );
                cp.search1();
                ok[ 0 ] &= eq( cp.searchCombineIndexForTest(), 0, "precondition: Combine is independent" );
                paint( tp );
                tp.handleLegendClick( click( tp, hit( tp, "Europe", true ).bounds ) );
                ok[ 0 ] &= eq( cp.searchCombineIndexForTest(), 1, "Combine goes to A AND B" );
                ok[ 0 ] &= eq( shown( tp ), "A/goose/Berlin/2013", "Europe and Avian" );
                // ... and from "A OR B"
                cp.setSearchCombineForTest( 2 );
                paint( tp );
                tp.handleLegendClick( click( tp, hit( tp, "Europe", true ).bounds ) );
                ok[ 0 ] &= eq( cp.searchCombineIndexForTest(), 1, "Combine goes to A AND B from A OR B too" );
                // a box that cannot match leaves Combine alone
                cp.setSearchCombineForTest( 2 );
                cp.userSelectModeForTest( false, SearchMode.REGEX );
                cp.getSearchTextField1().setText( "(" );
                cp.search1();
                paint( tp );
                tp.handleLegendClick( click( tp, hit( tp, "Asia", true ).bounds ) );
                ok[ 0 ] &= eq( cp.searchCombineIndexForTest(), 2, "a broken regular expression in the other box: Combine stays" );
                cp.getSearchTextField1().setText( "" );
                cp.search1();
                cp.setSearchCombineForTest( 2 );
                paint( tp );
                tp.handleLegendClick( click( tp, hit( tp, "Asia", true ).bounds ) );
                ok[ 0 ] &= eq( cp.searchCombineIndexForTest(), 2, "an empty other box: Combine stays" );
                ok[ 0 ] &= eq( counts( tp ), "4 of 14", "Asia alone" );
                // a number is asked for by value
                cp.setShowOnlyMatches( false );
                tp.setColorByPropertyRef( "data:segment" );
                if ( tp.getPropertyColorScheme().isGradient() ) {
                    tp.toggleColorByMode();
                }
                paint( tp );
                ok[ 0 ] &= ck( !tp.getPropertyColorScheme().isGradient(), "precondition: three numbers as colours" );
                h = hit( tp, "2", true );
                ok[ 0 ] &= ck( h != null, "a number's count can be clicked" );
                if ( h != null ) {
                    tp.handleLegendClick( click( tp, h.bounds ) );
                    ok[ 0 ] &= eq( cp.searchBoxForTest( true ) + " | " + cp.getSearchTextField0().getText(), "data:segment | equals (=) | 2",
                                   "a number is asked for by value" );
                    ok[ 0 ] &= eq( counts( tp ), "5 of 14", "the tips with segment 2" );
                }
                // a taxonomy slot has no search field of its own: its counts are not clicked
                cp.setShowOnlyMatches( false );
                tp.setColorByPropertyRef( PropertyColorScheme.TAX_CODE_REF );
                paint( tp );
                ok[ 0 ] &= ck( ( tp.getPropertyColorScheme() != null ) && ( tp.getPropertyColorScheme().numberOfValues() == 2 ),
                               "precondition: coloured by taxonomy code" );
                ok[ 0 ] &= eq( hits( tp, true ), "", "a taxonomy field's counts are not clicked" );
            } );
        }
        finally {
            close( mf );
        }
        return ok[ 0 ];
    }

    // ---- a row is a group of spellings ------------------------------------------------------------------------

    private static boolean spellings() throws Exception {
        final boolean[] ok = { true };
        final Phylogeny phy = read( DEMO );
        setProperty( phy.getNode( "A/swine/Ohio/2009" ), "data:host", "pig", "xsd:string" ); // Swine and pig are one row: Pig
        setProperty( phy.getNode( "A/Perth/2014" ), REGION, " South.Pacific  (W) ", "xsd:string" );
        final MainFrame mf = open( phy );
        try {
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                final ControlPanel cp = mf.getMainPanel().getControlPanel();
                tp.setColorByPropertyRef( "data:host" );
                paint( tp );
                final Object[] pig = tp.legendRowSearch( "Pig" );
                ok[ 0 ] &= ck( pig != null, "the row Pig has a search" );
                if ( pig != null ) {
                    ok[ 0 ] &= eq( pig[ 0 ] + " | " + ( (SearchMode) pig[ 1 ] ).label() + " | " + pig[ 2 ], "data:host | regex | ^\\s*(?:Swine|pig)\\s*$",
                                   "every spelling the tree holds for the row, in code order" );
                }
                final TreePanel.LegendHit h = hit( tp, "Pig", true );
                ok[ 0 ] &= ck( h != null, "Pig's count" );
                if ( h != null ) {
                    tp.handleLegendClick( click( tp, h.bounds ) );
                    ok[ 0 ] &= eq( shown( tp ), "A/swine/Iowa/2009, A/swine/Ohio/2009", "both spellings' tips, and no other" );
                }
                cp.setShowOnlyMatches( false );
                tp.setColorByPropertyRef( REGION );
                paint( tp );
                final Object[] sp = tp.legendRowSearch( "South.Pacific (W)" );
                ok[ 0 ] &= ck( sp != null, "the row with the dot and the brackets has a search" );
                if ( sp != null ) {
                    ok[ 0 ] &= eq( sp[ 2 ], "^\\s*South\\.Pacific\\s+\\(W\\)\\s*$", "its signs are taken literally, a run of blanks as \\s+" );
                    tp.showOnlyLegendRow( "South.Pacific (W)" );
                    ok[ 0 ] &= eq( shown( tp ), "A/Perth/2014", "... and it finds its tip" );
                }
                ok[ 0 ] &= ck( tp.legendRowSearch( "Atlantis" ) == null, "a value the tree does not hold has no search" );
            } );
        }
        finally {
            close( mf );
        }
        return ok[ 0 ];
    }

    // ---- the date sliders -------------------------------------------------------------------------------------

    private static boolean dateSliders() throws Exception {
        final boolean[] ok = { true };
        // no numeric date field, or every tip on one date: no sliders
        final Phylogeny one_date = read( DEMO );
        for( final PhylogenyNode tip : one_date.getExternalNodes() ) {
            setProperty( tip, DATE, "2012.5", "xsd:decimal" );
        }
        final Phylogeny as_text = read( DEMO );
        for( final PhylogenyNode tip : as_text.getExternalNodes() ) {
            setProperty( tip, DATE, "about " + tip.getNodeData().getProperties().getProperties( DATE ).get( 0 ).getValue(), "xsd:string" );
        }
        final Phylogeny other_name = read( DEMO );
        for( final PhylogenyNode tip : other_name.getExternalNodes() ) {
            setProperty( tip, "data:my_num_date", tip.getNodeData().getProperties().getProperties( DATE ).get( 0 ).getValue(), "xsd:decimal" );
            drop( tip, DATE );
        }
        final Object[][] none = { { "every tip on one date", one_date }, { "the dates as text", as_text },
                { "a field of another name", other_name }, { "a tree without dates", read( "forester/demo/color-branches.xml" ) } };
        for( final Object[] n : none ) {
            final MainFrame f = open( (Phylogeny) n[ 1 ] );
            SwingUtilities.invokeAndWait( () -> ok[ 0 ] &= ck( !f.getMainPanel().getControlPanel().isDateFilterOfferedForTest(),
                                                               n[ 0 ] + ": no date sliders" ) );
            close( f );
        }
        final MainFrame mf = open( read( DEMO ) );
        try {
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                final ControlPanel cp = mf.getMainPanel().getControlPanel();
                ok[ 0 ] &= ck( cp.isDateFilterOfferedForTest(), "the demo has a numeric num_date: the sliders are offered" );
                if ( !cp.isDateFilterOfferedForTest() ) {
                    return;
                }
                final javax.swing.JSlider from = cp.dateSliderForTest( true );
                final javax.swing.JSlider to = cp.dateSliderForTest( false );
                ok[ 0 ] &= eq( from.getValue() + " " + to.getValue() + " of " + to.getMaximum(), "0 1000 of 1000", "they open on the whole range" );
                ok[ 0 ] &= eq( cp.dateReadoutForTest(), "2009-04-02 to 2018-11-25", "the readout: the first and the last date" );
                ok[ 0 ] &= ck( !cp.isShowOnlyMatches(), "precondition: the switch is off" );
                // From: the dates run from 2009.25 to 2018.90; step 300 is 2012.145, asked half a step wider
                cp.setSearchInverseForTest( true );
                from.setValue( 300 );
                ok[ 0 ] &= eq( cp.searchBoxForTest( false ) + " | " + cp.getSearchTextField1().getText() + " | " + cp.rangeHighForTest( false ),
                               "data:num_date | range | 2012.140175 | 2018.904825", "Search B asks the range" );
                ok[ 0 ] &= ck( cp.isShowOnlyMatches() && !mf.getOptions().isInverseSearchResult(), "Show Only Matches on, Inverse off" );
                ok[ 0 ] &= eq( counts( tp ), "9 of 14", "the tips dated from 2012.14 on" );
                ok[ 0 ] &= eq( cp.dateReadoutForTest(), "2012-02-23 to 2018-11-25", "the readout follows" );
                to.setValue( 500 ); // 2014.075: Rome, at 2014.10, is out
                ok[ 0 ] &= eq( cp.getSearchTextField1().getText() + " | " + cp.rangeHighForTest( false ), "2012.140175 | 2014.079825", "To moves the upper bound" );
                ok[ 0 ] &= eq( shown( tp ), "A/Paris/2012, A/goose/Berlin/2013, A/isolate_17/2012, A/isolate_22/2013", "the tips of the span" );
                // a tip dated exactly at a handle is in: Paris is 2012.40, step 326.4...; the nearest step below and above
                // From never passes To
                from.setValue( 700 );
                ok[ 0 ] &= eq( from.getValue() + " " + to.getValue(), "700 700", "To gives way to From" );
                ok[ 0 ] &= eq( cp.getSearchTextField1().getText() + " | " + cp.rangeHighForTest( false ), "2016.000175 | 2016.009825", "one step's span" );
                ok[ 0 ] &= eq( tp.tipFilterNoMatch() + "", "14", "no tip in it: every tip is shown, and the chip says so" );
                to.setValue( 200 );
                ok[ 0 ] &= eq( from.getValue() + " " + to.getValue(), "200 200", "From gives way to To" );
                // the whole range asks nothing: Search B, the sliders' own, is cleared
                to.setValue( 1000 );
                from.setValue( 0 );
                ok[ 0 ] &= eq( cp.getSearchTextField1().getText() + "|" + cp.rangeHighForTest( false ), "|", "the whole range clears Search B" );
                ok[ 0 ] &= eq( counts( tp ), "all", "... and every tip is shown" );
                // the sliders follow a range typed into Search B: the first step at or after 2011, the last at or before 2014
                cp.setSearchBox( false, DATE, SearchMode.RANGE, "2011", "2014" );
                cp.search1();
                ok[ 0 ] &= eq( from.getValue() + " " + to.getValue(), "182 492", "the sliders follow a typed range" );
                ok[ 0 ] &= eq( cp.dateReadoutForTest(), "2011-01-03 to 2013-12-31", "... and the readout" );
                // a slider put where the search already is asks nothing new
                final int changes = tp.tipFilterChangesForTest();
                // (a press on a knob fires a change that moves nothing)
                for( final javax.swing.event.ChangeListener l : from.getChangeListeners() ) {
                    l.stateChanged( new javax.swing.event.ChangeEvent( from ) );
                }
                ok[ 0 ] &= eq( cp.getSearchTextField1().getText(), "2011", "a slider where the search already is leaves the typed range" );
                ok[ 0 ] &= eq( tp.tipFilterChangesForTest(), changes, "... and the tree" );
                // while a slider is dragged the readout follows at once; the search waits for the release
                from.setValueIsAdjusting( true );
                from.setValue( 300 );
                ok[ 0 ] &= eq( cp.dateReadoutForTest() + " | " + cp.getSearchTextField1().getText(), "2012-02-23 to 2013-12-31 | 2011",
                               "dragged: the readout follows, the search has not moved yet" );
                from.setValueIsAdjusting( false );
                ok[ 0 ] &= eq( cp.getSearchTextField1().getText(), "2012.140175", "released: the search follows" );
                // Search B asks something else: the sliders show the whole range, and going there clears nothing
                cp.setSearchBox( false, "Any Text", SearchMode.CONTAINS, "Human", "" );
                cp.search1();
                ok[ 0 ] &= eq( from.getValue() + " " + to.getValue(), "0 1000", "another search in B: the sliders show the whole range" );
                // with Search A asking too, the two narrow each other
                search( cp, "Europe" );
                cp.setSearchCombineForTest( 0 );
                from.setValue( 400 ); // 2013.11
                ok[ 0 ] &= eq( cp.searchCombineIndexForTest(), 1, "the sliders set Combine to A AND B" );
                ok[ 0 ] &= eq( shown( tp ), "A/Rome/2014, A/goose/Berlin/2013, A/isolate_31/2014", "Europe, from 2013.11 on" );
                // Reset: the sliders are back on the whole range
                mf.resetToDefaults();
            } );
            SwingUtilities.invokeAndWait( () -> {
            } );
            SwingUtilities.invokeAndWait( () -> {
                final ControlPanel cp = mf.getMainPanel().getControlPanel();
                ok[ 0 ] &= ck( !cp.isShowOnlyMatches(), "Reset switches Show Only Matches off" );
            } );
        }
        finally {
            close( mf );
        }
        return ok[ 0 ];
    }

    // ---- the saved figure -------------------------------------------------------------------------------------

    private static boolean figure() throws Exception {
        final boolean[] ok = { true };
        final File dir = Files.createTempDirectory( "aptx-som-figure" ).toFile();
        final File filtered = new File( dir, "filtered.xml" );
        final File plain = new File( dir, "plain.xml" );
        final File odd = new File( dir, "odd.xml" );
        final MainFrame mf = open( read( DEMO ) );
        try {
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                final ControlPanel cp = mf.getMainPanel().getControlPanel();
                ok[ 0 ] &= ck( !MainFrame.writeAsPhyloXml( tp, mf.getOptions(), false, plain ), "written" );
                ok[ 0 ] &= ck( FigureSpec.readFrom( tp.getPhylogeny() ).get( "onlymatches" ) == null,
                               "a tree shown whole: its figure says nothing about Show Only Matches" );
                search( cp, "Europe" );
                cp.setSearchBox( false, DATE, SearchMode.RANGE, "2013", "2015" );
                cp.search1();
                cp.setSearchCombineForTest( 1 );
                cp.setShowOnlyMatches( true );
                ok[ 0 ] &= eq( shown( tp ), "A/Rome/2014, A/goose/Berlin/2013, A/isolate_31/2014", "precondition: Europe, 2013 to 2015" );
                ok[ 0 ] &= ck( !MainFrame.writeAsPhyloXml( tp, mf.getOptions(), false, filtered ), "written" );
                final FigureSpec f = FigureSpec.readFrom( tp.getPhylogeny() );
                ok[ 0 ] &= eq( f.get( "onlymatches" ) + " | " + f.get( "search.a" ) + " | " + f.get( "search.b" ) + " | " + f.get( "search.combine" )
                        + " | " + f.get( "search.matchcase" ) + " | " + f.get( "search.inverse" ),
                               "true | Any Text~CONTAINS~Europe~ | data:num_date~RANGE~2013~2015 | and | false | false", "the figure's words" );
                // signs the figure's own format uses, in a search
                cp.getSearchTextField1().setText( "" );
                cp.search1();
                cp.userSelectModeForTest( true, SearchMode.REGEX );
                cp.setSearchCaseSensitiveForTest( true );
                search( cp, "^A/(Rome|Paris)/.*$|x~y;z=%7E" );
                ok[ 0 ] &= eq( shown( tp ), "A/Paris/2012, A/Rome/2014", "precondition: the regular expression finds two" );
                ok[ 0 ] &= ck( !MainFrame.writeAsPhyloXml( tp, mf.getOptions(), false, odd ), "written" );
                // the switch off again: the figure says nothing again
                cp.setShowOnlyMatches( false );
                tp.syncFigureToTree();
                ok[ 0 ] &= ck( FigureSpec.readFrom( tp.getPhylogeny() ).get( "onlymatches" ) == null,
                               "the switch off again: the figure says nothing about Show Only Matches" );
            } );
        }
        finally {
            close( mf );
        }
        final MainFrame again = open( FigureRenderer.readTrees( filtered )[ 0 ] );
        try {
            SwingUtilities.invokeAndWait( () -> {
            } );
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = again.getMainPanel().getCurrentTreePanel();
                final ControlPanel cp = again.getMainPanel().getControlPanel();
                ok[ 0 ] &= ck( cp.isShowOnlyMatches(), "the file opens with Show Only Matches on" );
                ok[ 0 ] &= eq( cp.searchBoxForTest( true ) + " | " + cp.getSearchTextField0().getText(), "Any Text | contains | Europe", "Search A as saved" );
                ok[ 0 ] &= eq( cp.searchBoxForTest( false ) + " | " + cp.getSearchTextField1().getText() + " | " + cp.rangeHighForTest( false ),
                               "data:num_date | range | 2013 | 2015", "Search B as saved" );
                ok[ 0 ] &= eq( cp.searchCombineIndexForTest(), 1, "Combine as saved" );
                ok[ 0 ] &= eq( shown( tp ), "A/Rome/2014, A/goose/Berlin/2013, A/isolate_31/2014", "... and shows the tips it showed" );
                ok[ 0 ] &= eq( counts( tp ), "3 of 14", "the chip's counts" );
                ok[ 0 ] &= eq( tp.readWholeTree( () -> tp.getPhylogeny().getNumberOfExternalNodes() ), 14, "the tree holds every tip" );
                // a tree saved whole, opened beside it: the window's searches and switch are left alone
                try {
                    AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { FigureRenderer.readTrees( plain )[ 0 ] }, "plain", "", again.getConfiguration(),
                                                   again.getMainPanel() );
                }
                catch ( final Exception e ) {
                    ok[ 0 ] = ck( false, "second tab: " + e );
                }
                ok[ 0 ] &= ck( cp.isShowOnlyMatches() && cp.getSearchTextField0().getText().equals( "Europe" ),
                               "a tree saved whole leaves the window's searches and switch alone" );
            } );
        }
        finally {
            close( again );
        }
        final MainFrame third = open( FigureRenderer.readTrees( odd )[ 0 ] );
        try {
            SwingUtilities.invokeAndWait( () -> {
            } );
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = third.getMainPanel().getCurrentTreePanel();
                final ControlPanel cp = third.getMainPanel().getControlPanel();
                ok[ 0 ] &= eq( cp.searchBoxForTest( true ) + " | " + cp.getSearchTextField0().getText(),
                               "Any Text | regex | ^A/(Rome|Paris)/.*$|x~y;z=%7E", "a search with the format's own signs comes back to the letter" );
                ok[ 0 ] &= eq( cp.getSearchTextField1().getText(), "", "an empty box comes back empty" );
                ok[ 0 ] &= ck( third.getOptions().isSearchCaseSensitive(), "Match Case as saved" );
                ok[ 0 ] &= eq( shown( tp ), "A/Paris/2012, A/Rome/2014", "... and finds what it found" );
            } );
        }
        finally {
            close( third );
        }
        return ok[ 0 ];
    }

    // ---- the chip and a legend moved by hand ------------------------------------------------------------------

    private static boolean chipOnTheHeadLegend() throws Exception {
        final boolean[] ok = { true };
        final MainFrame mf = open( read( DEMO ) );
        try {
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                final ControlPanel cp = mf.getMainPanel().getControlPanel();
                tp.setColorByPropertyRef( REGION );
                search( cp, "Asia" );
                cp.setShowOnlyMatches( true );
                paint( tp );
                final Rectangle home_chip = new Rectangle( tp.tipFilterChipBoundsForTest() );
                final Rectangle home_legend = new Rectangle( tp.sharedLegendBoundsForTest() );
                ok[ 0 ] &= ck( ( home_chip.y + home_chip.height ) <= home_legend.y, "at home the chip heads the legends: " + home_chip + " over " + home_legend );
                // the legend moved by hand: the chip stands on it
                tp.setLegendOffsetForTest( new Point( 220, 310 ) );
                paint( tp );
                final Rectangle chip = tp.tipFilterChipBoundsForTest();
                final Rectangle legend = tp.sharedLegendBoundsForTest();
                ok[ 0 ] &= ck( !legend.equals( home_legend ), "precondition: the legend moved: " + legend );
                ok[ 0 ] &= eq( chip.x + " " + ( legend.y - ( chip.y + chip.height ) ), legend.x + " 4", "the chip stands on the moved legend, at its left edge" );
                final Rectangle x = tp.tipFilterChipCloseForTest();
                ok[ 0 ] &= ck( ( x != null ) && chip.contains( x.getCenterX(), x.getCenterY() ), "its close control moved with it" );
                // sent home again, the chip is back in the corner
                tp.setLegendOffsetForTest( null );
                paint( tp );
                ok[ 0 ] &= eq( tp.tipFilterChipBoundsForTest(), home_chip, "the legend home again: the chip too" );
                // no legend: the corner
                tp.setLegendOffsetForTest( new Point( 220, 310 ) );
                tp.setColorByPropertyRef( null );
                paint( tp );
                ok[ 0 ] &= eq( tp.tipFilterChipBoundsForTest(), home_chip, "no legend to stand on: the corner" );
            } );
        }
        finally {
            close( mf );
        }
        return ok[ 0 ];
    }
}
