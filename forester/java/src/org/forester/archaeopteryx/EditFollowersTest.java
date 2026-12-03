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
import java.awt.GraphicsEnvironment;
import java.awt.Window;
import java.io.File;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import javax.swing.JTable;
import javax.swing.SwingUtilities;
import javax.swing.text.JTextComponent;

import org.forester.archaeopteryx.TreePanel.CLADE_LABEL_ANGLE;
import org.forester.archaeopteryx.TreePanel.CLADE_VIS;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;

/**
 * What is derived from node data follows an EDIT of that data, wherever the edit comes from -- the node editor's
 * Write, or a bulk write (Extract Data from Labels, writing the clade taxa by rank):
 * <ol>
 * <li>the clade bands: a tip given another genus leaves its old genus's band (they had kept the old assignment until
 * something else rebuilt them);</li>
 * <li>a colour-strip annotation column: a tip given a value the column has never seen gets a colour cell (the column
 * kept the scheme of the values it was built with, and drew no cell);</li>
 * <li>a read-only node window: it shows the node as it now is after a bulk write too (only a Write from a node window
 * had refreshed it) -- while an editable window keeps what is being typed.</li>
 * </ol>
 * And what must NOT happen: a colour picked on a legend changes how the tree is shown, not its data, and recolours
 * the bands without rebuilding them ({@link RankPaletteTest} pins the counts; here, that it holds after the change).
 * Headful (createInstance); a green no-op when headless.
 */
public final class EditFollowersTest {

    private static final String DEMO = "forester/demo/clade-boxes.xml";

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "EditFollowers: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        try {
            boolean ok = bandsFollowAWrite();
            ok = bandsFollowAReroot() && ok; // one failed check must not skip the next
            ok = columnFollowsAWrite() && ok;
            ok = nodeWindowFollowsBulkWrites() && ok;
            return ok;
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return fail( "unexpected " + e );
        }
    }

    // ---- (1) the clade bands ----------------------------------------------------------------------------------

    private static boolean bandsFollowAWrite() throws Exception {
        final MainFrame mf = open( "bands" );
        final boolean[] ok = { true };
        try {
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                tp.setCladeLevels( Arrays.asList( new CladeLevel.Spec( "genus", CLADE_LABEL_ANGLE.VERTICAL ) ),
                                   CLADE_VIS.BOXES, false, TaxonSource.TREE );
                // a genus band of several tips, and one of them
                CladeBand band = null;
                for( final CladeBand b : tp.cladeBandsForTest() ) {
                    if ( b.getRoot().getNumberOfExternalNodes() >= 3 ) {
                        band = b;
                        break;
                    }
                }
                if ( band == null ) {
                    ok[ 0 ] = fail( "precondition: the demo must place a genus of at least three tips" );
                    return;
                }
                final String genus = band.getTaxon();
                final PhylogenyNode tip = band.getRoot().getAllExternalDescendants().get( 0 );
                ok[ 0 ] &= check( genus.equals( genusBandOf( tp, tip ) ), "precondition: the tip sits in the " + genus
                        + " band" );
                // the node editor's Write gives the tip a genus of its own
                tp.showNodeEditFrame( tip );
                final NodeFrame edit = lastNodeFrame();
                edit.getForm().setTextForTest( NodeDataDraft.TAX_SCI_NAME, "Novovirus" );
                edit.getForm().setTextForTest( NodeDataDraft.TAX_RANK, "genus" );
                ok[ 0 ] &= check( edit.writeNow(), "precondition: the write went through" );
                edit.close();
                final String now = genusBandOf( tp, tip );
                ok[ 0 ] &= check( !genus.equals( now ), "the clade bands must follow a node-data write: the tip given "
                        + "genus Novovirus still sits in the " + genus + " band" );
                ok[ 0 ] &= check( hasBand( tp, "Novovirus" ), "...and Novovirus, now placed, has a band" );
                // a colour picked on the legend changes how the tree is SHOWN: the bands are recoloured, not rebuilt
                final int rebuilds = tp.cladeBandRebuildsForTest();
                tp.setRankColorOverride( "genus", "Novovirus", new Color( 0x123456 ) );
                ok[ 0 ] &= check( tp.cladeBandRebuildsForTest() == rebuilds, "a colour picked on the legend must not "
                        + "rebuild the bands (" + ( tp.cladeBandRebuildsForTest() - rebuilds ) + " rebuilds)" );
                // and undo takes the tip back into its genus
                tp.undo();
                ok[ 0 ] &= check( genus.equals( genusBandOf( tp, tip( tp, tip.getId() ) ) ),
                                  "undo must take the tip back into the " + genus + " band" );
            } );
        }
        finally {
            dispose( mf );
        }
        return ok[ 0 ];
    }

    /**
     * A reroot changes the clades: the bands are those of the rerooted tree, as a fresh opening of it draws them (the
     * archaeopteryx.js session's repro, 2026-12-03: tips a1,a2 = X | b1,b2 = Y | c1 = X, rerooted at b1; 0.11.204 kept
     * the Y band on its old root, spanning a1, a2, b2 and c1).
     */
    private static boolean bandsFollowAReroot() throws Exception {
        final Phylogeny phy = Phylogeny.createInstanceFromNhxString( "(((a1:1,a2:1):1,(b1:1,b2:1):1):1,c1:1)" );
        for( final PhylogenyNode n : phy.getExternalNodes() ) {
            final org.forester.phylogeny.data.Taxonomy t = new org.forester.phylogeny.data.Taxonomy();
            t.setScientificName( n.getName().startsWith( "b" ) ? "Y" : "X" );
            t.setRank( "genus" );
            n.getNodeData().setTaxonomy( t );
        }
        phy.setRooted( true );
        final String[] after = { null };
        final Phylogeny[] rerooted = { null };
        final MainFrame[] mf = new MainFrame[ 1 ];
        SwingUtilities.invokeAndWait( () -> mf[ 0 ] = MainFrameApplication
                .createInstance( new Phylogeny[] { phy }, new Configuration(), "reroot" ) );
        try {
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                tp.setCladeLevels( Arrays.asList( new CladeLevel.Spec( "genus", CLADE_LABEL_ANGLE.VERTICAL ) ),
                                   CLADE_VIS.BOXES, false, TaxonSource.TREE );
                PhylogenyNode b1 = null;
                for( final PhylogenyNode n : tp.getPhylogeny().getExternalNodes() ) {
                    if ( "b1".equals( n.getName() ) ) {
                        b1 = n;
                    }
                }
                tp.reRoot( b1 );
                after[ 0 ] = bandsAsText( tp );
                rerooted[ 0 ] = tp.getPhylogeny().copy();
            } );
        }
        finally {
            dispose( mf[ 0 ] );
        }
        final MainFrame fresh = open( rerooted[ 0 ], "fresh" );
        final String[] expected = { null };
        try {
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = fresh.getMainPanel().getCurrentTreePanel();
                tp.setCladeLevels( Arrays.asList( new CladeLevel.Spec( "genus", CLADE_LABEL_ANGLE.VERTICAL ) ),
                                   CLADE_VIS.BOXES, false, TaxonSource.TREE );
                expected[ 0 ] = bandsAsText( tp );
            } );
        }
        finally {
            dispose( fresh );
        }
        return check( "[X[a1, a2, c1], Y[b1], Y[b2]]".equals( expected[ 0 ] ), "precondition: the rerooted tree opened afresh "
                + "has its own bands, got " + expected[ 0 ] )
                && check( expected[ 0 ].equals( after[ 0 ] ), "the clade bands must follow a reroot: " + after[ 0 ]
                        + ", a fresh opening of the rerooted tree " + expected[ 0 ] );
    }

    /** Each band as taxon[its tips], sorted. */
    private static String bandsAsText( final TreePanel tp ) {
        final List<String> out = new ArrayList<>();
        for( final CladeBand b : tp.cladeBandsForTest() ) {
            final List<String> tips = new ArrayList<>();
            for( final PhylogenyNode n : b.getRoot().getAllExternalDescendants() ) {
                tips.add( n.getName() );
            }
            java.util.Collections.sort( tips );
            out.add( b.getTaxon() + tips );
        }
        java.util.Collections.sort( out );
        return out.toString();
    }

    /** The taxon of the band whose clade holds {@code tip} (the nearest band root at or above it), or null. */
    private static String genusBandOf( final TreePanel tp, final PhylogenyNode tip ) {
        for( PhylogenyNode n = tip; n != null; n = n.getParent() ) {
            for( final CladeBand b : tp.cladeBandsForTest() ) {
                if ( b.getRoot() == n ) {
                    return b.getTaxon();
                }
            }
        }
        return null;
    }

    private static boolean hasBand( final TreePanel tp, final String taxon ) {
        for( final CladeBand b : tp.cladeBandsForTest() ) {
            if ( taxon.equals( b.getTaxon() ) ) {
                return true;
            }
        }
        return false;
    }

    // ---- (2) a colour-strip annotation column ------------------------------------------------------------------

    private static boolean columnFollowsAWrite() throws Exception {
        final MainFrame mf = open( "column" );
        final boolean[] ok = { true };
        try {
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                tp.setAnnotationColumns( Arrays.asList(
                        new AnnotationColumns.ColumnSpec( "vipr:Host", AnnotationColumns.Type.COLOR_STRIP ) ) );
                final PhylogenyNode tip = tp.getPhylogeny().getExternalNodes().get( 0 );
                ok[ 0 ] &= check( ( tp.annotationColumnsForTest() != null )
                        && ( tp.annotationColumnsForTest().cellColor( tip, 0 ) != null ),
                                  "precondition: the host column draws a cell for the tip" );
                // the node editor's Write gives the tip a host no tip had
                tp.showNodeEditFrame( tip );
                final NodeFrame edit = lastNodeFrame();
                final JTable props = edit.getForm().propertyTableForTest();
                int row = -1;
                for( int r = 0; r < props.getRowCount(); ++r ) {
                    if ( "vipr:Host".equals( props.getValueAt( r, 0 ) ) ) {
                        row = r;
                    }
                }
                if ( row < 0 ) {
                    ok[ 0 ] = fail( "precondition: the editor lists the tip's vipr:Host" );
                    edit.close();
                    return;
                }
                props.setValueAt( "Penguin", row, 1 );
                ok[ 0 ] &= check( edit.writeNow(), "precondition: the write went through" );
                edit.close();
                ok[ 0 ] &= check( tp.annotationColumnsForTest().cellColor( tip, 0 ) != null,
                                  "an annotation column must follow a node-data write: the tip's new host, Penguin, "
                                          + "draws no cell" );
            } );
        }
        finally {
            dispose( mf );
        }
        return ok[ 0 ];
    }

    // ---- (3) a read-only node window -------------------------------------------------------------------------

    private static boolean nodeWindowFollowsBulkWrites() throws Exception {
        final boolean[] ok = { true };
        // (a) Extract Data from Labels, on a tip named by a UniProt header
        final Phylogeny headers = Phylogeny.createInstanceFromNhxString(
                "((A,B),C)" );
        final String[] uniprot = { "sp|P0AEX9|MALE_ECOLI Maltose-binding periplasmic protein OS=Escherichia coli OX=83333 GN=malE PE=1 SV=1",
                "tr|Q12345|Q12345_YEAST Some other protein OS=Saccharomyces cerevisiae OX=4932 GN=G3 PE=4 SV=1",
                "sp|P69905|HBA_HUMAN Hemoglobin subunit alpha OS=Homo sapiens OX=9606 GN=HBA1 PE=1 SV=2" };
        for( int i = 0; i < 3; ++i ) {
            headers.getExternalNodes().get( i ).setName( uniprot[ i ] );
        }
        final MainFrame[] mf = new MainFrame[ 1 ];
        SwingUtilities.invokeAndWait( () -> mf[ 0 ] = MainFrameApplication
                .createInstance( new Phylogeny[] { headers }, new Configuration(), "extract" ) );
        try {
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                final PhylogenyNode viewed = tp.getPhylogeny().getExternalNodes().get( 0 );
                final PhylogenyNode typed_on = tp.getPhylogeny().getExternalNodes().get( 1 );
                tp.showNodeFrameForTest( viewed );
                final NodeFrame view = lastNodeFrame();
                ok[ 0 ] &= check( ( view != null ) && !view.isEditable() && viewed.getName().equals( valueOf( view,
                        NodeDataDraft.NAME ) ), "precondition: a read-only window shows the tip's header" );
                // an editor on another tip, with something typed and not written
                tp.showNodeEditFrame( typed_on );
                final NodeFrame edit = lastNodeFrame();
                edit.getForm().setTextForTest( NodeDataDraft.TAX_COMMON_NAME, "being typed" );
                final String old_name = viewed.getName();
                final int n = mf[ 0 ].extractLabelDataAndRefit( tp );
                ok[ 0 ] &= check( ( n == 3 ) && !old_name.equals( viewed.getName() ), "precondition: the extraction "
                        + "changed the names (" + n + " tips; the viewed tip is now \"" + viewed.getName() + "\")" );
                ok[ 0 ] &= check( viewed.getName().equals( valueOf( view, NodeDataDraft.NAME ) ),
                                  "a read-only node window must follow a bulk write (Extract Data from Labels): it shows \""
                                          + valueOf( view, NodeDataDraft.NAME ) + "\", the node is \"" + viewed.getName()
                                          + "\"" );
                ok[ 0 ] &= check( "being typed".equals( valueOf( edit, NodeDataDraft.TAX_COMMON_NAME ) ) && edit.isDirty(),
                                  "an editor keeps what is being typed through a bulk write elsewhere" );
                edit.getForm().setTextForTest( NodeDataDraft.TAX_COMMON_NAME, "" );
                edit.close();
                view.close();
            } );
        }
        finally {
            dispose( mf[ 0 ] );
        }
        // (b) writing the clade taxa by rank, viewed on a clade's root
        final MainFrame mf2 = open( "clade-taxa" );
        try {
            SwingUtilities.invokeAndWait( () -> {
                final TreePanel tp = mf2.getMainPanel().getCurrentTreePanel();
                tp.setCladeLevels( Arrays.asList( new CladeLevel.Spec( "genus", CLADE_LABEL_ANGLE.VERTICAL ) ),
                                   CLADE_VIS.BOXES, false, TaxonSource.TREE );
                PhylogenyNode root = null;
                for( final CladeBand b : tp.cladeBandsForTest() ) {
                    if ( !b.getRoot().isExternal() && !b.getRoot().getNodeData().isHasTaxonomy() ) {
                        root = b.getRoot();
                        break;
                    }
                }
                if ( root == null ) {
                    ok[ 0 ] = fail( "precondition: a genus clade whose root carries no taxonomy yet" );
                    return;
                }
                tp.showNodeFrameForTest( root );
                final NodeFrame view = lastNodeFrame();
                final String shown = valueOf( view, NodeDataDraft.TAX_SCI_NAME ); // no taxonomy: no field at all
                ok[ 0 ] &= check( ( shown == null ) || shown.isEmpty(),
                                  "precondition: the window shows no taxonomy on the clade's root, shows " + shown );
                final int written = tp.writeCladeTaxonomiesByRank( "genus", false, TaxonSource.TREE );
                ok[ 0 ] &= check( ( written > 0 ) && root.getNodeData().isHasTaxonomy(),
                                  "precondition: the clade taxa were written (" + written + ")" );
                final String sci = root.getNodeData().isHasTaxonomy()
                        ? root.getNodeData().getTaxonomy().getScientificName() : null;
                ok[ 0 ] &= check( ( sci != null ) && sci.equals( valueOf( view, NodeDataDraft.TAX_SCI_NAME ) ),
                                  "a read-only node window must follow a bulk write (the clade taxa): it shows \""
                                          + valueOf( view, NodeDataDraft.TAX_SCI_NAME ) + "\", the node has \"" + sci
                                          + "\"" );
                view.close();
            } );
        }
        finally {
            dispose( mf2 );
        }
        return ok[ 0 ];
    }

    // ---- helpers ------------------------------------------------------------------------------------------------

    private static MainFrame open( final String name ) throws Exception {
        final File file = new File( System.getProperty( "user.dir" ), DEMO );
        return open( FigureRenderer.readTrees( file )[ 0 ], name );
    }

    private static MainFrame open( final Phylogeny phy, final String name ) throws Exception {
        final MainFrame[] mf = new MainFrame[ 1 ];
        SwingUtilities.invokeAndWait( () -> mf[ 0 ] = MainFrameApplication
                .createInstance( new Phylogeny[] { phy }, new Configuration(), name ) );
        return mf[ 0 ];
    }

    private static void dispose( final MainFrame mf ) throws Exception {
        SwingUtilities.invokeAndWait( () -> {
            for( final Window w : Window.getWindows() ) {
                if ( ( w instanceof NodeFrame ) && w.isDisplayable() ) {
                    w.dispose();
                }
            }
            mf.dispose();
        } );
    }

    /** The node window opened last. */
    private static NodeFrame lastNodeFrame() {
        final List<NodeFrame> frames = new ArrayList<>();
        for( final Window w : Window.getWindows() ) {
            if ( ( w instanceof NodeFrame ) && w.isDisplayable() ) {
                frames.add( (NodeFrame) w );
            }
        }
        return frames.isEmpty() ? null : frames.get( frames.size() - 1 );
    }

    private static PhylogenyNode tip( final TreePanel tp, final long id ) {
        return tp.getPhylogeny().getNode( id );
    }

    private static String valueOf( final NodeFrame fr, final String key ) {
        final javax.swing.JComponent c = fr.getForm().fieldForTest( key );
        return ( c instanceof JTextComponent ) ? ( (JTextComponent) c ).getText() : null;
    }

    private static boolean check( final boolean condition, final String message ) {
        return condition || fail( message );
    }

    private static boolean fail( final String message ) {
        System.out.println( "  [EditFollowersTest] " + message );
        return false;
    }

    private EditFollowersTest() {
    }
}
