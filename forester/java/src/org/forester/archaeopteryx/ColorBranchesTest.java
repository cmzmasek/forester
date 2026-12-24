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
import java.awt.image.BufferedImage;
import java.io.File;

import javax.swing.SwingUtilities;

import org.forester.archaeopteryx.Options.PHYLOGENY_GRAPHICS_TYPE;
import org.forester.archaeopteryx.Options.TREE_ORIENTATION;
import org.forester.io.parsers.nhx.NHXParser;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.BranchColor;
import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.data.Property.AppliesTo;
import org.forester.phylogeny.factories.ParserBasedPhylogenyFactory;

/**
 * "Color Branches": the Color-by field paints the branches. The rule (a node's own value, else the one value all
 * its children's branches share), the switch (offered where there is a field to color by, on, Reset, a saved
 * figure), what steps aside and what does not (the file's branch colors; Colorize Subtrees; Color by off), the
 * picture in all five layouts, the level of detail, and that the colors are worked out once.
 */
public final class ColorBranchesTest {

    private static final String     DEMO    = "forester/demo/color-branches.xml";
    private static final Object[][] LAYOUTS = {
            { "root at the left", PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR, TREE_ORIENTATION.ROOT_LEFT },
            { "root at the top", PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR, TREE_ORIENTATION.ROOT_TOP },
            { "root at the bottom", PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR, TREE_ORIENTATION.ROOT_BOTTOM },
            { "circular", PHYLOGENY_GRAPHICS_TYPE.CIRCULAR, TREE_ORIENTATION.ROOT_LEFT },
            { "unrooted", PHYLOGENY_GRAPHICS_TYPE.UNROOTED, TREE_ORIENTATION.ROOT_LEFT } };

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( ok ? "ColorBranches: OK." : "ColorBranches: FAILED." );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        try {
            if ( GraphicsEnvironment.isHeadless() ) {
                return true;
            }
            boolean ok = theRule();
            ok &= numbers();
            ok &= theSwitch();
            ok &= whatStepsAside();
            ok &= fiveLayouts();
            ok &= levelOfDetail();
            return ok;
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
    }

    private static boolean ck( final boolean b, final String what ) {
        if ( !b ) {
            System.out.println( "ColorBranchesTest FAILED: " + what );
        }
        return b;
    }

    private static MainFrame open( final Phylogeny phy ) throws Exception {
        final MainFrame[] mf = new MainFrame[ 1 ];
        SwingUtilities.invokeAndWait( () -> {
            mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] {}, new Configuration(), "color branches" );
            AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { phy }, "color branches", "", mf[ 0 ].getConfiguration(),
                                           mf[ 0 ].getMainPanel() );
            mf[ 0 ]._window.setSize( 1300, 850 );
            mf[ 0 ]._window.validate();
        } );
        return mf[ 0 ];
    }

    private static Phylogeny read( final String path ) throws Exception {
        return FigureRenderer.readTrees( new File( System.getProperty( "user.dir" ), path ) )[ 0 ];
    }

    private static Phylogeny newick( final String nh ) throws Exception {
        return ParserBasedPhylogenyFactory.getInstance().create( nh, new NHXParser() )[ 0 ];
    }

    private static void put( final PhylogenyNode n, final String ref, final String value, final String type ) {
        if ( n.getNodeData().getProperties() == null ) {
            n.getNodeData().setProperties( new PropertiesList() );
        }
        n.getNodeData().getProperties().addProperty( new Property( ref, value, "", type, AppliesTo.NODE ) );
    }

    private static BufferedImage paint( final MainFrame mf, final TreePanel tp ) {
        mf.showWhole();
        tp.paintImmediately( 0, 0, tp.getWidth(), tp.getHeight() );
        final BufferedImage img = new BufferedImage( tp.getWidth(), tp.getHeight(), BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = img.createGraphics();
        tp.printAll( g );
        g.dispose();
        return img;
    }

    /** The screen's paint of what is in view (the level of detail is the screen's alone). */
    private static BufferedImage screen( final TreePanel tp ) {
        final java.awt.Rectangle vr = tp.getVisibleRect();
        final BufferedImage img = new BufferedImage( vr.width, vr.height, BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = img.createGraphics();
        g.setRenderingHints( tp.screenRenderingHintsForTest() );
        g.translate( -vr.x, -vr.y );
        g.setClip( vr );
        tp.paintPhylogeny( g, false, false, 0, 0, 0, 0 );
        g.dispose();
        return img;
    }

    /** Pixels within a little of {@code c} (a slanted line is antialiased). */
    private static int near( final BufferedImage img, final Color c ) {
        int n = 0;
        for( int y = 0; y < img.getHeight(); ++y ) {
            for( int x = 0; x < img.getWidth(); ++x ) {
                final int p = img.getRGB( x, y );
                final int d = Math.abs( ( ( p >> 16 ) & 0xff ) - c.getRed() ) + Math.abs( ( ( p >> 8 ) & 0xff ) - c.getGreen() )
                        + Math.abs( ( p & 0xff ) - c.getBlue() );
                if ( d < 40 ) {
                    ++n;
                }
            }
        }
        return n;
    }

    // ---- the rule, on the demo: one named clade per case ------------------------------------------------------

    private static boolean theRule() throws Exception {
        final boolean[] ok = { true };
        final MainFrame mf = open( read( DEMO ) );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
            final Phylogeny phy = tp.getPhylogeny();
            final PropertyColorScheme s = tp.getPropertyColorScheme();
            ok[ 0 ] &= ck( tp.isColorByProperty() && "data:host".equals( tp.getColorByPropertyRef() )
                    && tp.shows( DisplayOption.COLOR_BRANCHES ) && tp.fieldPaintsBranches(),
                           "the demo opens colored by host, with Color Branches on" );
            if ( !ok[ 0 ] ) {
                mf.dispose();
                return;
            }
            final Color human = s.colorFor( phy.getNode( "A/Texas/2012" ) ), avian = s.colorFor( phy.getNode( "A/duck/Hunan/2011" ) );
            final Color swine = s.colorFor( phy.getNode( "A/swine/Iowa/2019" ) ), bat = s.colorFor( phy.getNode( "A/bat/Peru/2010" ) );
            ok[ 0 ] &= ck( ( human != null ) && ( avian != null ) && ( swine != null ) && ( bat != null )
                    && ( new java.util.HashSet<Color>( java.util.Arrays.asList( human, avian, swine, bat ) ).size() == 4 ),
                           "precondition: four hosts, four colors" );
            ok[ 0 ] &= ck( human.equals( tp.fieldBranchColor( phy.getNode( "A/Texas/2012" ) ) )
                    && swine.equals( tp.fieldBranchColor( phy.getNode( "A/swine/Ohio/2015" ) ) ),
                           "a tip's branch wears the tip's color" );
            ok[ 0 ] &= ck( tp.fieldBranchColor( phy.getNode( "A/environment/Iowa/2020" ) ) == null,
                           "a tip without a value: the default ink" );
            ok[ 0 ] &= ck( human.equals( tp.fieldBranchColor( phy.getNode( "humans" ) ) ),
                           "a clade of one value wears it: " + tp.fieldBranchColor( phy.getNode( "humans" ) ) );
            ok[ 0 ] &= ck( avian.equals( tp.fieldBranchColor( phy.getNode( "birds" ) ) )
                    && avian.equals( tp.fieldBranchColor( phy.getNode( "birds_inner" ) ) ),
                           "...through a nested clade too" );
            ok[ 0 ] &= ck( tp.fieldBranchColor( phy.getNode( "mixed" ) ) == null, "two values: the default ink" );
            ok[ 0 ] &= ck( tp.fieldBranchColor( phy.getNode( "gap" ) ) == null,
                           "one value and a tip without one: the default ink" );
            ok[ 0 ] &= ck( bat.equals( tp.fieldBranchColor( phy.getNode( "inferred" ) ) ),
                           "a node stating its own value wears it, whatever is below: "
                                   + tp.fieldBranchColor( phy.getNode( "inferred" ) ) );
            ok[ 0 ] &= ck( tp.fieldBranchColor( phy.getNode( "birds" ).getParent() ) == null,
                           "the clade over birds and mixed: the default ink" );
            ok[ 0 ] &= ck( tp.fieldBranchColor( null ) == null, "no node, no color" );
            // the node at a branch's end and its hover glow follow the branch
            ok[ 0 ] &= ck( avian.equals( tp.getGraphicsForNodeBoxWithColorForParentBranch( phy.getNode( "birds" ) ) )
                    && tp.getTreeColorSet().getBranchColor()
                            .equals( tp.getGraphicsForNodeBoxWithColorForParentBranch( phy.getNode( "mixed" ) ) ),
                           "the node's outline is its branch's color" );
            ok[ 0 ] &= ck( avian.equals( tp.nodeDisplayColor( phy.getNode( "birds" ) ) )
                    && ( tp.nodeDisplayColor( phy.getNode( "mixed" ) ) == null ), "...and so is what glows" );
            // worked out once, and again after an edit
            paint( mf, tp );
            final int builds = tp.fieldBranchBuildsForTest();
            screen( tp );
            screen( tp );
            ok[ 0 ] &= ck( ( builds > 0 ) && ( tp.fieldBranchBuildsForTest() == builds ),
                           "two paints work nothing out again: " + builds + " -> " + tp.fieldBranchBuildsForTest() );
            // an editor's write: the tip without a host gets one, and its clade becomes one value
            put( phy.getNode( "A/environment/Iowa/2020" ), "data:host", "Swine", "xsd:string" );
            tp.setEdited( true );
            ok[ 0 ] &= ck( tp.isColorByProperty() && ( tp.fieldBranchColor( phy.getNode( "gap" ) ) != null )
                    && tp.fieldBranchColor( phy.getNode( "gap" ) ).equals( tp.getPropertyColorScheme().colorFor( phy.getNode( "A/swine/Iowa/2019" ) ) )
                    && ( tp.fieldBranchBuildsForTest() == ( builds + 1 ) ),
                           "after an edit the colors are worked out again: gap is one value now ("
                                   + tp.fieldBranchColor( phy.getNode( "gap" ) ) + ", builds " + tp.fieldBranchBuildsForTest() + ")" );
            mf.dispose();
        } );
        return ok[ 0 ];
    }

    // ---- a gradient: each tip its own color; equal numbers are one value --------------------------------------

    private static boolean numbers() throws Exception {
        final boolean[] ok = { true };
        final Phylogeny phy = newick( "(((a:1,b:1)same:1,(c:1,d:1)differ:1):1,((e:1,f:1):1,(g:1,h:1):1):1,((i:1,j:1):1,(k:1,l:1):1):1,(m:1,n:1):1)r" );
        final String[] tips = { "a", "b", "c", "d", "e", "f", "g", "h", "i", "j", "k", "l", "m", "n" };
        for( int i = 0; i < tips.length; ++i ) {
            put( phy.getNode( tips[ i ] ), "data:year", ( i == 1 ) ? "2000.0" : String.valueOf( 2000 + i ), "xsd:decimal" );
            put( phy.getNode( tips[ i ] ), "data:group", ( i < 2 ) ? "one" : ( i < 4 ) ? "two" : ( ( i % 2 ) == 0 ) ? "three" : "four", "xsd:string" );
        }
        final MainFrame mf = open( phy );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
            mf.getMainPanel().getControlPanel().demoSelectColorByProperty( "data:year" );
            final Phylogeny p = tp.getPhylogeny();
            ok[ 0 ] &= ck( tp.isColorByProperty() && tp.getPropertyColorScheme().isGradient() && tp.fieldPaintsBranches(),
                           "precondition: thirteen years color as a gradient" );
            if ( ok[ 0 ] ) {
                final Color a = tp.fieldBranchColor( p.getNode( "a" ) ), c = tp.fieldBranchColor( p.getNode( "c" ) );
                ok[ 0 ] &= ck( ( a != null ) && ( c != null ) && !a.equals( c ), "each tip's branch has its own color" );
                ok[ 0 ] &= ck( a.equals( tp.fieldBranchColor( p.getNode( "same" ) ) ),
                               "2000 and 2000.0 are one value: their clade wears it" );
                ok[ 0 ] &= ck( tp.fieldBranchColor( p.getNode( "differ" ) ) == null, "2002 and 2003 are two: the default ink" );
                // another field, no edit: the branches follow it
                mf.getMainPanel().getControlPanel().demoSelectColorByProperty( "data:group" );
                final Color two = tp.getPropertyColorScheme().colorFor( p.getNode( "c" ) );
                ok[ 0 ] &= ck( "data:group".equals( tp.getColorByPropertyRef() ) && ( two != null )
                        && two.equals( tp.fieldBranchColor( p.getNode( "differ" ) ) ),
                               "colored by another field, the branches are that field's: " + tp.fieldBranchColor( p.getNode( "differ" ) ) );
            }
            mf.dispose();
        } );
        return ok[ 0 ];
    }

    // ---- the switch -------------------------------------------------------------------------------------------

    private static boolean theSwitch() throws Exception {
        final boolean[] ok = { true };
        final MainFrame mf = open( read( DEMO ) );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
            final ControlPanel cp = mf.getMainPanel().getControlPanel();
            ok[ 0 ] &= ck( DisplayOption.COLOR_BRANCHES.isCheckedByDefault() && "Color Branches".equals( DisplayOption.COLOR_BRANCHES.title() ),
                           "\"Color Branches\", on by default" );
            ok[ 0 ] &= ck( cp.isCheckboxRowVisibleForTest( DisplayOption.COLOR_BRANCHES ) && cp.currentValueOf( DisplayOption.COLOR_BRANCHES ),
                           "offered and ticked on a tree with a field to color by" );
            cp.setCheckbox( DisplayOption.COLOR_BRANCHES, false );
            ok[ 0 ] &= ck( !tp.shows( DisplayOption.COLOR_BRANCHES ) && !tp.fieldPaintsBranches() && tp.isColorByProperty(),
                           "unticked, the field colors labels and tips only" );
            final FigureSpec written = FigureSpec.capture( tp );
            ok[ 0 ] &= ck( Boolean.FALSE.equals( written.shows( DisplayOption.COLOR_BRANCHES ) ), "the figure remembers the switch" );
            mf.resetToDefaults();
            ok[ 0 ] &= ck( tp.shows( DisplayOption.COLOR_BRANCHES ) && cp.currentValueOf( DisplayOption.COLOR_BRANCHES ),
                           "Reset to Defaults ticks it again" );
            // Color by off: nothing paints the branches
            cp.setCheckbox( DisplayOption.COLOR_BRANCHES, true );
            cp.demoSelectColorByProperty( "data:host" );
            ok[ 0 ] &= ck( tp.fieldPaintsBranches(), "precondition: painting again" );
            tp.setColorByPropertyRef( null );
            ok[ 0 ] &= ck( !tp.fieldPaintsBranches(), "Color by off: the field paints no branch" );
            mf.dispose();
        } );
        final Phylogeny saved_off = read( DEMO );
        FigureSpec.writeToTree( saved_off, FigureSpec.parse( "v1;show.COLOR_BRANCHES=false" ) );
        final MainFrame off = open( saved_off );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = off.getMainPanel().getCurrentTreePanel();
            ok[ 0 ] &= ck( !tp.shows( DisplayOption.COLOR_BRANCHES ) && tp.isColorByProperty() && !tp.fieldPaintsBranches(),
                           "a figure saved with Color Branches off opens with it off" );
            off.dispose();
        } );
        final MainFrame plain = open( newick( "((A:1,B:1):1,(C:1,D:1):1)r" ) );
        SwingUtilities.invokeAndWait( () -> {
            ok[ 0 ] &= ck( !plain.getMainPanel().getControlPanel().isCheckboxRowVisibleForTest( DisplayOption.COLOR_BRANCHES )
                    && !plain.getMainPanel().getCurrentTreePanel().fieldPaintsBranches(),
                           "a tree with nothing to color by is not offered the checkbox" );
            plain.dispose();
        } );
        return ok[ 0 ];
    }

    // ---- what steps aside -------------------------------------------------------------------------------------

    private static boolean whatStepsAside() throws Exception {
        final boolean[] ok = { true };
        final Color file = new Color( 255, 0, 255 );
        final Phylogeny phy = read( DEMO );
        phy.getNode( "humans" ).getBranchData().setBranchColor( new BranchColor( file ) );
        phy.getNode( "mixed" ).getBranchData().setBranchColor( new BranchColor( file ) );
        final MainFrame mf = open( phy );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
            final ControlPanel cp = mf.getMainPanel().getControlPanel();
            final Phylogeny p = tp.getPhylogeny();
            cp.setCheckbox( DisplayOption.USE_STYLE, true );
            ok[ 0 ] &= ck( tp.shows( DisplayOption.USE_STYLE ) && tp.fieldPaintsBranches(), "precondition: the file's colors are in use" );
            final Color human = tp.getPropertyColorScheme().colorFor( p.getNode( "A/Texas/2012" ) );
            final BufferedImage on = paint( mf, tp );
            ok[ 0 ] &= ck( human.equals( tp.getGraphicsForNodeBoxWithColorForParentBranch( p.getNode( "humans" ) ) )
                    && tp.getTreeColorSet().getBranchColor().equals( tp.getGraphicsForNodeBoxWithColorForParentBranch( p.getNode( "mixed" ) ) )
                    && ( near( on, file ) == 0 ),
                           "while the field paints the branches the file's branch colors are not shown, on a colored branch or a plain one: "
                                   + near( on, file ) + " px in the file's color" );
            cp.setCheckbox( DisplayOption.COLOR_BRANCHES, false );
            final BufferedImage off = paint( mf, tp );
            ok[ 0 ] &= ck( file.equals( tp.getGraphicsForNodeBoxWithColorForParentBranch( p.getNode( "humans" ) ) )
                    && file.equals( tp.nodeDisplayColor( p.getNode( "mixed" ) ) ) && ( near( off, file ) > 50 ),
                           "Color Branches off: the file's colors are back: " + near( off, file ) + " px" );
            mf.dispose();
        } );
        // Colorize Subtrees, once applied, paints the branches
        final MainFrame ranks = open( read( "forester/demo/colorize-by-rank.xml" ) );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = ranks.getMainPanel().getCurrentTreePanel();
            final ControlPanel cp = ranks.getMainPanel().getControlPanel();
            final java.util.List<PropertyColorScheme.VisCandidate> offered = tp.getVisualizationCandidates();
            final java.util.List<RankSourcePanel.Coverage> cov = RankSourcePanel.coverage( tp.getPhylogeny(), null, TaxonSource.TREE );
            ok[ 0 ] &= ck( !offered.isEmpty() && !cov.isEmpty(), "precondition: colorize-by-rank.xml has a field and a rank" );
            if ( ok[ 0 ] ) {
                final String ref = offered.get( 0 )._ref;
                cp.demoSelectColorByProperty( ref );
                ok[ 0 ] &= ck( tp.isColorByProperty() && tp.fieldPaintsBranches(), "precondition: colored by " + ref );
                final int clades = tp.colorByRank( RankSourcePanel.defaultRank( cov, 20 ), TaxonSource.TREE );
                cp.demoSelectColorByProperty( ref );
                ok[ 0 ] &= ck( ( clades > 0 ) && tp.isColorByProperty() && tp.shows( DisplayOption.COLOR_BRANCHES ) && !tp.fieldPaintsBranches(),
                               "after Colorize Subtrees (" + clades + " clades) the field, chosen again, does not paint the branches" );
            }
            ranks.dispose();
        } );
        return ok[ 0 ];
    }

    // ---- the picture ------------------------------------------------------------------------------------------

    private static boolean fiveLayouts() throws Exception {
        final boolean[] ok = { true };
        final MainFrame mf = open( read( DEMO ) );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
            final ControlPanel cp = mf.getMainPanel().getControlPanel();
            final Color avian = tp.getPropertyColorScheme().colorFor( tp.getPhylogeny().getNode( "A/duck/Hunan/2011" ) );
            for( final Object[] layout : LAYOUTS ) {
                tp.setPhylogenyGraphicsType( ( PHYLOGENY_GRAPHICS_TYPE ) layout[ 1 ] );
                tp.setTreeOrientation( ( TREE_ORIENTATION ) layout[ 2 ] );
                cp.setCheckbox( DisplayOption.COLOR_BRANCHES, true );
                final int on = near( paint( mf, tp ), avian );
                cp.setCheckbox( DisplayOption.COLOR_BRANCHES, false );
                final int off = near( paint( mf, tp ), avian );
                // off: the four tips' labels and dots; on: their branches and the two clades' as well
                ok[ 0 ] &= ck( ( off > 50 ) && ( ( on - off ) > 150 ),
                               "the birds' branches are drawn in their color (" + layout[ 0 ] + "): " + off + " px without, " + on + " with" );
            }
            mf.dispose();
        } );
        return ok[ 0 ];
    }

    // ---- the level of detail: a subtree within one pixel row is one line, in its branch's color ---------------

    private static boolean levelOfDetail() throws Exception {
        final boolean[] ok = { true };
        final String[] hosts = { "Human", "Avian", "Swine", "Bat" };
        final PhylogenyNode root = new PhylogenyNode();
        for( int h = 0; h < hosts.length; ++h ) {
            final PhylogenyNode host = new PhylogenyNode();
            host.setDistanceToParent( 1 );
            for( int c = 0; c < 300; ++c ) {
                final PhylogenyNode clade = new PhylogenyNode();
                clade.setDistanceToParent( 1 );
                for( int t = 0; t < 20; ++t ) { // twenty tips: under one pixel row
                    final PhylogenyNode tip = new PhylogenyNode();
                    tip.setName( "t" + h + "_" + c + "_" + t );
                    tip.setDistanceToParent( 1 + ( t % 7 ) );
                    put( tip, "data:host", hosts[ h ], "xsd:string" );
                    clade.addAsChild( tip );
                }
                clade.getChildNode( 0 ).getBranchData().setBranchColor( new BranchColor( new Color( 255, 0, 255 ) ) );
                host.addAsChild( clade );
            }
            root.addAsChild( host );
        }
        final Phylogeny phy = new Phylogeny();
        phy.setRoot( root );
        phy.setRooted( true );
        phy.externalNodesHaveChanged();
        final MainFrame mf = open( phy );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
            final ControlPanel cp = mf.getMainPanel().getControlPanel();
            tp.setPhylogenyGraphicsType( PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
            tp.setTreeOrientation( TREE_ORIENTATION.ROOT_LEFT );
            cp.demoSelectColorByProperty( "data:host" );
            cp.setCheckbox( DisplayOption.USE_STYLE, true );
            cp.setCheckbox( DisplayOption.COLOR_BRANCHES, true );
            ok[ 0 ] &= ck( tp.fieldPaintsBranches() && tp.shows( DisplayOption.USE_STYLE ), "precondition: 24,000 tips colored by host" );
            final Color human = tp.getPropertyColorScheme().colorFor( tp.getPhylogeny().getNode( "t0_0_0" ) );
            mf.showWhole();
            mf._window.validate();
            ok[ 0 ] &= ck( ( 2 * tp.getYdistance() ) < TreePanel.LOD_MAX_ROW_SPACING, "precondition: the tips are "
                    + ( 2 * tp.getYdistance() ) + " px apart" );
            final BufferedImage on = screen( tp );
            final int lines_on = tp.subtreesDrawnAsLinesForTest();
            ok[ 0 ] &= ck( ( lines_on > 0 ) && ( near( on, human ) > 200 ) && ( near( on, new Color( 255, 0, 255 ) ) == 0 ),
                           "subtrees of one value are one line each, in that color: " + lines_on + " lines, " + near( on, human ) + " px" );
            cp.setCheckbox( DisplayOption.COLOR_BRANCHES, false );
            screen( tp );
            ok[ 0 ] &= ck( tp.subtreesDrawnAsLinesForTest() == 0,
                           "control: with the file's colors shown, a subtree holding one is painted branch by branch: "
                                   + tp.subtreesDrawnAsLinesForTest() );
            mf.dispose();
        } );
        return ok[ 0 ];
    }

    private ColorBranchesTest() {
    }
}
