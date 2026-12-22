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

package org.forester.io.parsers.util;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import org.forester.io.parsers.json.AuspiceJsonParser;
import org.forester.io.parsers.nhx.NHXParser;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.data.Property.AppliesTo;

/**
 * Headless test of {@link BranchEvents} and of the two readers that use it: the mutations an Auspice / Nextstrain
 * JSON states in {@code branch_attrs.mutations} and the ones a bracket annotation {@code mutations="..."} lists
 * (TreeTime) each become one {@code aptx:branch_event} on the branch. The forms and the fixture are joint with
 * Archaeopteryx.js (its test/data/mutation-events/auspice-genes.json).
 */
public final class BranchEventsTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "BranchEvents: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        try {
            return lists() && nexus() && auspice();
        }
        catch ( final Exception e ) {
            e.printStackTrace();
            return fail( "unexpected exception: " + e );
        }
    }

    /** A node's properties in order: an event as "^value", anything else as "ref=value" ("^" too when on the branch). */
    private static String list( final PhylogenyNode n ) {
        final StringBuilder sb = new StringBuilder();
        final PropertiesList pl = n.getNodeData().getProperties();
        if ( pl != null ) {
            for( final Property p : pl.getProperties() ) {
                sb.append( sb.length() > 0 ? " | " : "" ).append( p.getAppliesTo() == AppliesTo.PARENT_BRANCH ? "^" : "" )
                        .append( BranchEvents.REF.equals( p.getRef() ) ? "" : p.getRef() + "=" ).append( p.getValue() );
            }
        }
        return sb.toString();
    }

    /** What a list of mutations becomes, piece by piece. */
    private static boolean lists() {
        final String[][] cases = { { "A123G,G468A", "^nuc:A123G | ^nuc:G468A" }, { " A123G , G468A ", "^nuc:A123G | ^nuc:G468A" },
                { "S:D614G, A123G,,:A1G", "^S:D614G | ^nuc:A123G" }, { "3", "" }, { "none", "" }, { "", "" }, { "  ", "" },
                { "A1G;C2T", "" }, { "{A1G,C2T}", "^nuc:A1G | ^nuc:C2T" }, { " {A1G,C2T} ", "^nuc:A1G | ^nuc:C2T" }, { "{A1G", "" }, { "{A1G,C2T", "^nuc:C2T" }, { "A1G,C2T}", "^nuc:A1G" },
                { "A1G}", "" }, { "{", "" }, { "{}", "" }, { "G451R, Y409-, *5Q, a1g", "^nuc:G451R | ^nuc:Y409- | ^nuc:*5Q | ^nuc:a1g" },
                { "PB1-F2:N66S,del69-70,S:", "^PB1-F2:N66S" }, { "A33R", "^nuc:A33R" }, { "ORF1ab:nsp3:K5R", "^ORF1ab:nsp3:K5R" },
                { "nuc:A1G", "^nuc:A1G" }, { "S:W34J-N:A1G", "" }, { "S:W34J.N:A1G", "" }, { "S/T:W34J", "" }, { "S :W34J", "" },
                { "::W34J", "" }, { "AA12G", "" }, { "A12GG", "" }, { "A12", "" }, { "12G", "" }, { "A-12G", "" },
                { "gp41.1:A1G,E6-AP:A1G,ORF_1:A1G,A33R:K5R", "^gp41.1:A1G | ^E6-AP:A1G | ^ORF_1:A1G | ^A33R:K5R" } };
        for( final String[] c : cases ) {
            final PhylogenyNode n = new PhylogenyNode();
            BranchEvents.addFromMutationList( n, c[ 0 ] );
            if ( !c[ 1 ].equals( list( n ) ) ) {
                return fail( "mutations=\"" + c[ 0 ] + "\" should give [" + c[ 1 ] + "], gives [" + list( n ) + "]" );
            }
            if ( c[ 1 ].isEmpty() && ( n.getNodeData().getProperties() != null ) ) {
                return fail( "mutations=\"" + c[ 0 ] + "\" makes no event and should leave the node without a property list" );
            }
        }
        final PhylogenyNode n = new PhylogenyNode();
        BranchEvents.addFromMutationList( n, null );
        if ( n.getNodeData().getProperties() != null ) {
            return fail( "no value, no event" );
        }
        BranchEvents.add( n, "S:D614G" );
        final Property p = n.getNodeData().getProperties().getProperties().get( 0 );
        if ( !"aptx:branch_event".equals( p.getRef() ) || !"xsd:string".equals( p.getDataType() )
                || ( p.getAppliesTo() != AppliesTo.PARENT_BRANCH ) || !"".equals( p.getUnit() == null ? "" : p.getUnit() )
                || !"".equals( p.getIdRef() == null ? "" : p.getIdRef() ) || !"nuc:".equals( BranchEvents.NUCLEOTIDE_PREFIX ) ) {
            return fail( "an event is aptx:branch_event, xsd:string, on the parent branch, without unit or id_ref" );
        }
        return true;
    }

    private static Phylogeny nexus( final String nh ) throws Exception {
        final NHXParser p = new NHXParser();
        p.setParseBeastStyleExtendedTags( true );
        p.setSource( nh );
        return p.parse()[ 0 ];
    }

    /** The bracket annotation: the text stays, the events come directly after it, whatever the key's case. */
    private static boolean nexus() throws Exception {
        Phylogeny p = nexus( "((A[&mutations=\"A54G,T92C\",mcc=3,rate=0.5]:1.0,B[&mcc=\"A1G\"]:1.0)x[&mutations=\"S:D614G, G7A,,none\"]:1,C:2);" );
        // a tree with mutations and no node age is TreeTime's: its text properties are treetime:
        if ( !"treetime:mutations=A54G,T92C | ^nuc:A54G | ^nuc:T92C | treetime:mcc=3 | treetime:rate=0.5".equals( list( p.getNode( "A" ) ) ) ) {
            return fail( "A: the text, then its events, then the other fields: [" + list( p.getNode( "A" ) ) + "]" );
        }
        if ( !"treetime:mcc=A1G".equals( list( p.getNode( "B" ) ) ) ) {
            return fail( "B: mcc is no list of mutations: [" + list( p.getNode( "B" ) ) + "]" );
        }
        if ( !"treetime:mutations=S:D614G, G7A,,none | ^S:D614G | ^nuc:G7A".equals( list( p.getNode( "x" ) ) ) ) {
            return fail( "x: a piece with its own prefix as it is, what reads as no mutation left to the text: ["
                    + list( p.getNode( "x" ) ) + "]" );
        }
        if ( !"".equals( list( p.getNode( "C" ) ) ) ) {
            return fail( "C states nothing" );
        }
        // the key in another case: the events all the same (the text keeps the ref it had)
        p = nexus( "(A[&Mutations=\"A1G\"]:1.0,B[&MUTATIONS=\"C2T\"]:1.0);" );
        if ( !list( p.getNode( "A" ) ).endsWith( "=A1G | ^nuc:A1G" ) || !list( p.getNode( "B" ) ).endsWith( "=C2T | ^nuc:C2T" ) ) {
            return fail( "the key in any case: [" + list( p.getNode( "A" ) ) + "] [" + list( p.getNode( "B" ) ) + "]" );
        }
        // a count or a word under the key: the text only
        p = nexus( "(A[&mutations=3]:1.0,B[&mutations=\"none\"]:1.0);" );
        if ( list( p.getNode( "A" ) ).contains( "^" ) || list( p.getNode( "B" ) ).contains( "^" )
                || !list( p.getNode( "A" ) ).endsWith( "mutations=3" ) ) {
            return fail( "a count or a word is no mutation: [" + list( p.getNode( "A" ) ) + "] [" + list( p.getNode( "B" ) ) + "]" );
        }
        return true;
    }

    private static final String AUSPICE = "{\"version\":\"v2\",\"meta\":{\"title\":\"m\"},\"tree\":{\"name\":\"root\","
            + "\"node_attrs\":{\"div\":0},\"branch_attrs\":{\"mutations\":{\"nuc\":[\"C5T\"]}},\"children\":["
            + "{\"name\":\"X\",\"node_attrs\":{\"div\":2,\"country\":{\"value\":\"Peru\"}},\"branch_attrs\":{\"labels\":{\"clade\":\"20A\"},"
            + "\"mutations\":{\"nuc\":[\"A123G\",\"G7T\"],\"nsp1\":[\"K5R\"],\"S\":[\"D614G\",\"Y409-\"],\"ORF1a\":[\"T265I\"],"
            + "\"NUC\":[\"A1C\"],\"PB1-F2\":[\"N66S\"]}},\"children\":["
            + "{\"name\":\"A\",\"node_attrs\":{\"div\":3},\"branch_attrs\":{\"mutations\":{\"nuc\":[\"T9C\"],\"S\":[\" Q9* \"],\"p6\":[\"L1F\"]}}},"
            + "{\"name\":\"B\",\"node_attrs\":{\"div\":4},\"branch_attrs\":{\"mutations\":{\"nuc\":[\"\",\"  \",7,null,\"G8A\"],\"bad\":\"A2C\"}}}]},"
            + "{\"name\":\"C\",\"node_attrs\":{\"div\":1},\"branch_attrs\":{\"mutations\":{}}},"
            + "{\"name\":\"D\",\"node_attrs\":{\"div\":2},\"branch_attrs\":{\"mutations\":[\"A9C\"]}},"
            + "{\"name\":\"F\",\"node_attrs\":{\"div\":2},\"branch_attrs\":{\"mutations\":\"A9C\"}},"
            + "{\"name\":\"E\",\"node_attrs\":{\"div\":3}}]}}";

    /** Auspice: "<key>:<mutation>", gene keys in code-unit order, "nuc" last, after the node's other properties. */
    private static boolean auspice() throws Exception {
        final AuspiceJsonParser parser = new AuspiceJsonParser();
        parser.setSource( new StringBuffer( AUSPICE ) );
        final Phylogeny p = parser.parse()[ 0 ];
        final String[][] expected = { { "root", "^nuc:C5T" },
                { "X", "^NUC:A1C | ^ORF1a:T265I | ^PB1-F2:N66S | ^S:D614G | ^S:Y409- | ^nsp1:K5R | ^nuc:A123G | ^nuc:G7T" },
                { "A", "^S:Q9* | ^p6:L1F | ^nuc:T9C" } /* a gene key that sorts AFTER "nuc" still comes before it */, { "B", "^nuc:G8A" }, { "C", "" }, { "D", "" }, { "F", "" }, { "E", "" } };
        for( final String[] e : expected ) {
            final List<String> events = new ArrayList<String>();
            final List<String> all = new ArrayList<String>( Arrays.asList( list( p.getNode( e[ 0 ] ) ).split( " \\| " ) ) );
            for( final String s : all ) {
                if ( s.startsWith( "^" ) ) {
                    events.add( s );
                }
            }
            if ( !e[ 1 ].equals( String.join( " | ", events ) ) ) {
                return fail( "Auspice node " + e[ 0 ] + " should state [" + e[ 1 ] + "], states [" + String.join( " | ", events ) + "]" );
            }
        }
        // the events are the LAST of a node's properties, after its traits and its clade label
        final String x = list( p.getNode( "X" ) );
        if ( !x.contains( "nextstrain:country=Peru" ) || !x.contains( "nextstrain:clade_label=20A | ^NUC:A1C" )
                || !x.endsWith( "^nuc:G7T" ) || ( x.indexOf( "^" ) < x.indexOf( "nextstrain:clade_label" ) ) ) {
            return fail( "the events follow the node's other properties: [" + x + "]" );
        }
        return true;
    }

    private static boolean fail( final String message ) {
        System.out.println( "  [BranchEventsTest] " + message );
        return false;
    }
}
