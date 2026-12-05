// Tests the "All" and "None" buttons of Tools > Metadata Fields.
//
// FORESTER -- software libraries and applications
// for evolutionary biology research and applications.
//
// Copyright (C) 2026 Christian M. Zmasek
// All rights reserved
//
// This library is free software; you can redistribute it and/or
// modify it under the terms of the GNU Lesser General Public
// License as published by the Free Software Foundation; either
// version 2.1 of the License, or (at your option) any later version.
//
// This library is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
// Lesser General Public License for more details.
//
// You should have received a copy of the GNU Lesser General Public
// License along with this library; if not, write to the Free Software
// Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301, USA

package org.forester.archaeopteryx;

import java.awt.Component;
import java.awt.Container;
import java.awt.GraphicsEnvironment;
import java.awt.Window;
import java.util.ArrayList;
import java.util.List;
import java.util.function.Consumer;

import javax.swing.AbstractButton;
import javax.swing.JButton;
import javax.swing.JCheckBox;
import javax.swing.JDialog;
import javax.swing.JScrollPane;
import javax.swing.SwingUtilities;
import javax.swing.Timer;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.data.Property.AppliesTo;

/**
 * Tools &gt; Metadata Fields has two buttons, "All" and "None" (Christian, 2026-12-04; as Archaeopteryx.js): one
 * ticks every field, the other unticks every field, and both leave the dialog open. Driven in the REAL dialog, on a
 * tree with five fields of which one is shown as a heat-map column:
 * <ul>
 * <li>None, then OK: no column and no field in the label.</li>
 * <li>The dialog then opens with nothing ticked; All, then OK: every field is shown.</li>
 * <li>None then All in one sitting changes nothing: the column is still a heat map (a field's role is its row's,
 * not the button's), and the other four are in the label.</li>
 * </ul>
 * A no-op on a headless box.
 */
public final class MetadataFieldsAllNoneTest {

    private static final String[] FIELDS = { "data:region", "data:value", "data:seg_a", "data:seg_b", "data:seg_c" };

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "MetadataFieldsAllNone: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        try {
            final MainFrame[] mf = new MainFrame[ 1 ];
            SwingUtilities.invokeAndWait( () -> mf[ 0 ] = MainFrameApplication
                    .createInstance( new Phylogeny[] { tree() }, new Configuration(), "metadata fields" ) );
            final boolean[] ok = { true };
            try {
                final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                SwingUtilities.invokeAndWait( () -> heatMapOnValue( tp ) );
                // 1. None, then OK
                ok[ 0 ] &= inDialog( mf[ 0 ], d -> {
                    final List<JCheckBox> boxes = fieldBoxes( d );
                    ok[ 0 ] &= ck( ( boxes.size() == FIELDS.length ) && ( ticked( boxes ) == FIELDS.length ),
                                   "precondition: five fields, all ticked at first: " + ticked( boxes ) + " of " + boxes.size() );
                    ok[ 0 ] &= ck( "All".equals( button( d, "metadata-fields-all" ).getText() )
                            && "None".equals( button( d, "metadata-fields-none" ).getText() )
                            && ( button( d, "metadata-fields-all" ).getToolTipText() != null )
                            && ( button( d, "metadata-fields-none" ).getToolTipText() != null ), "the two buttons, named and with tooltips" );
                    button( d, "metadata-fields-none" ).doClick();
                    ok[ 0 ] &= ck( ticked( boxes ) == 0, "None unticks every field: " + ticked( boxes ) + " still ticked" );
                    ok[ 0 ] &= ck( d.isVisible(), "None leaves the dialog open" );
                } );
                SwingUtilities.invokeAndWait( () -> ok[ 0 ] &= ck( !tp.hasAnnotationColumns() && ( tp.getLabelPropertyRefs() != null )
                        && tp.getLabelPropertyRefs().isEmpty(), "None + OK: no column, no field in the label: columns "
                                + tp.hasAnnotationColumns() + ", label " + tp.getLabelPropertyRefs() ) );
                // 2. it opens with nothing ticked; All, then OK
                ok[ 0 ] &= inDialog( mf[ 0 ], d -> {
                    final List<JCheckBox> boxes = fieldBoxes( d );
                    ok[ 0 ] &= ck( ticked( boxes ) == 0, "precondition: nothing ticked after None: " + ticked( boxes ) );
                    button( d, "metadata-fields-all" ).doClick();
                    ok[ 0 ] &= ck( ticked( boxes ) == FIELDS.length, "All ticks every field: " + ticked( boxes ) );
                    ok[ 0 ] &= ck( d.isVisible(), "All leaves the dialog open" );
                } );
                SwingUtilities.invokeAndWait( () -> ok[ 0 ] &= ck( ( tp.getLabelPropertyRefs() != null )
                        && ( tp.getLabelPropertyRefs().size() == FIELDS.length ) && !tp.hasAnnotationColumns(),
                                                                   "All + OK: every field shown (in the label, where a field is by default): "
                                                                           + tp.getLabelPropertyRefs() ) );
                // 3. None then All in one sitting: each field comes back as what its row says
                SwingUtilities.invokeAndWait( () -> heatMapOnValue( tp ) );
                ok[ 0 ] &= inDialog( mf[ 0 ], d -> {
                    button( d, "metadata-fields-none" ).doClick();
                    button( d, "metadata-fields-all" ).doClick();
                } );
                SwingUtilities.invokeAndWait( () -> {
                    final List<AnnotationColumns.ColumnSpec> specs = tp.getAnnotationColumnSpecs();
                    ok[ 0 ] &= ck( ( specs != null ) && ( specs.size() == 1 ) && specs.get( 0 )._ref.equals( "data:value" )
                            && ( specs.get( 0 )._type == AnnotationColumns.Type.HEATMAP ), "None then All: the heat-map column is as it was" );
                    ok[ 0 ] &= ck( ( tp.getLabelPropertyRefs() != null ) && ( tp.getLabelPropertyRefs().size() == ( FIELDS.length - 1 ) )
                            && !tp.getLabelPropertyRefs().contains( "data:value" ), "None then All: the other four in the label: "
                                    + tp.getLabelPropertyRefs() );
                } );
            }
            finally {
                SwingUtilities.invokeAndWait( () -> mf[ 0 ].dispose() );
            }
            return ok[ 0 ];
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
    }

    private static void heatMapOnValue( final TreePanel tp ) {
        final List<AnnotationColumns.ColumnSpec> specs = new ArrayList<>();
        specs.add( new AnnotationColumns.ColumnSpec( "data:value", AnnotationColumns.Type.HEATMAP ) );
        tp.setAnnotationColumns( specs );
        tp.setLabelPropertyRefs( null ); // the default: every field that is no column
    }

    /**
     * Opens the chooser as the menu does, hands the dialog to {@code act} once it shows, then presses OK. A Timer
     * finds the modal dialog and gives up after ~9 s (closing it), so a missing dialog fails and does not hang.
     */
    private static boolean inDialog( final MainFrame mf, final Consumer<JDialog> act ) throws Exception {
        final boolean[] acted = { false };
        final long start = System.currentTimeMillis();
        final Timer[] timer = new Timer[ 1 ];
        timer[ 0 ] = new Timer( 100, e -> {
            JDialog found = null;
            for( final Window w : Window.getWindows() ) {
                if ( ( w instanceof JDialog ) && w.isShowing() && "Metadata Fields".equals( ( ( JDialog ) w ).getTitle() ) ) {
                    found = ( JDialog ) w;
                }
            }
            if ( found != null ) {
                timer[ 0 ].stop();
                try {
                    act.accept( found );
                    acted[ 0 ] = true;
                }
                finally {
                    final AbstractButton okb = buttonByText( found, "OK" );
                    if ( okb != null ) {
                        okb.doClick();
                    }
                    else {
                        found.dispose();
                    }
                }
            }
            else if ( ( System.currentTimeMillis() - start ) > 9000 ) {
                timer[ 0 ].stop();
                for( final Window w : Window.getWindows() ) {
                    if ( ( w instanceof JDialog ) && w.isShowing() ) {
                        w.dispose();
                    }
                }
            }
        } );
        timer[ 0 ].start();
        SwingUtilities.invokeAndWait( () -> mf.chooseAnnotationFields() ); // returns when the dialog has closed
        timer[ 0 ].stop();
        return ck( acted[ 0 ], "the Metadata Fields dialog must open" );
    }

    private static void collect( final Container c, final List<Component> out ) {
        for( final Component child : c.getComponents() ) {
            out.add( child );
            if ( child instanceof Container ) {
                collect( ( Container ) child, out );
            }
        }
    }

    /** The fields' own checkboxes: the ones inside the scrolling list (the normalize checkbox is outside it). */
    private static List<JCheckBox> fieldBoxes( final JDialog d ) {
        final List<Component> all = new ArrayList<>();
        collect( d.getContentPane(), all );
        final List<JCheckBox> out = new ArrayList<>();
        for( final Component c : all ) {
            if ( ( c instanceof JCheckBox ) && ( SwingUtilities.getAncestorOfClass( JScrollPane.class, c ) != null ) ) {
                out.add( ( JCheckBox ) c );
            }
        }
        return out;
    }

    private static int ticked( final List<JCheckBox> boxes ) {
        int n = 0;
        for( final JCheckBox b : boxes ) {
            if ( b.isSelected() ) {
                ++n;
            }
        }
        return n;
    }

    private static JButton button( final JDialog d, final String name ) {
        final List<Component> all = new ArrayList<>();
        collect( d.getContentPane(), all );
        for( final Component c : all ) {
            if ( ( c instanceof JButton ) && name.equals( c.getName() ) ) {
                return ( JButton ) c;
            }
        }
        throw new IllegalStateException( "no button named " + name );
    }

    private static AbstractButton buttonByText( final JDialog d, final String text ) {
        final List<Component> all = new ArrayList<>();
        collect( d.getContentPane(), all );
        for( final Component c : all ) {
            if ( ( c instanceof AbstractButton ) && text.equals( ( ( AbstractButton ) c ).getText() ) ) {
                return ( AbstractButton ) c;
            }
        }
        return null;
    }

    private static Phylogeny tree() {
        final PhylogenyNode root = new PhylogenyNode();
        final String[] regions = { "Asia", "Asia", "Europe", "Europe", "Africa", "Africa" };
        PhylogenyNode cur = root;
        for( int i = 0; i < 6; ++i ) {
            final PhylogenyNode in = new PhylogenyNode();
            cur.addAsChild( in );
            final PhylogenyNode leaf = new PhylogenyNode();
            leaf.setName( "t" + i );
            final PropertiesList pl = new PropertiesList();
            pl.addProperty( new Property( FIELDS[ 0 ], regions[ i ], "", "xsd:string", AppliesTo.NODE ) );
            pl.addProperty( new Property( FIELDS[ 1 ], String.valueOf( ( i + 1 ) * 5 ), "", "xsd:decimal", AppliesTo.NODE ) );
            pl.addProperty( new Property( FIELDS[ 2 ], String.valueOf( i + 1 ), "", "xsd:decimal", AppliesTo.NODE ) );
            pl.addProperty( new Property( FIELDS[ 3 ], String.valueOf( 6 - i ), "", "xsd:decimal", AppliesTo.NODE ) );
            pl.addProperty( new Property( FIELDS[ 4 ], String.valueOf( ( i % 3 ) + 1 ), "", "xsd:decimal", AppliesTo.NODE ) );
            leaf.getNodeData().setProperties( pl );
            in.addAsChild( leaf );
            cur = in;
        }
        final Phylogeny phy = new Phylogeny();
        phy.setRoot( root );
        phy.setRooted( true );
        phy.externalNodesHaveChanged();
        return phy;
    }

    private static boolean ck( final boolean condition, final String what ) {
        if ( !condition ) {
            System.out.println( "  [MetadataFieldsAllNoneTest] " + what );
        }
        return condition;
    }
}
