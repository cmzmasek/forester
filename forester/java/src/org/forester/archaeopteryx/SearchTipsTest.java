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

import java.util.ArrayList;
import java.util.Collections;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Set;
import java.util.TreeSet;

import org.forester.io.parsers.nhx.NHXParser;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyMethods.NDF;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.Confidence;
import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.data.Property.AppliesTo;
import org.forester.phylogeny.data.Sequence;
import org.forester.phylogeny.data.Taxonomy;
import org.forester.phylogeny.factories.ParserBasedPhylogenyFactory;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;

/**
 * The tips a search speaks for ({@link SearchTips}; the cases of Archaeopteryx.js's {@code testSearchTips} and
 * {@code testSearchBranchEvents}, with their answers as literals) and the narrowing of a tree to some of its tips
 * ({@link TipFilter}).
 */
public final class SearchTipsTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "SearchTips: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    private static boolean _ok;

    private static void expect( final String what, final String got, final String want ) {
        if ( !got.equals( want ) ) {
            System.out.println( "  [SearchTipsTest] " + what + ": got \"" + got + "\", expected \"" + want + "\"" );
            _ok = false;
        }
    }

    private static void check( final boolean c, final String what ) {
        if ( !c ) {
            System.out.println( "  [SearchTipsTest] " + what );
            _ok = false;
        }
    }

    public static boolean test() {
        _ok = true;
        try {
            theRule();
            branchEvents();
            queries();
            narrowing();
            liftAfterChanges();
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
        return _ok;
    }

    private static Phylogeny tree( final String nh ) throws Exception {
        final Phylogeny p = ParserBasedPhylogenyFactory.getInstance().create( nh, new NHXParser() )[ 0 ];
        p.setRooted( true );
        return p;
    }

    private static void put( final PhylogenyNode n, final String ref, final String value, final AppliesTo to ) {
        if ( n.getNodeData().getProperties() == null ) {
            n.getNodeData().setProperties( new PropertiesList() );
        }
        n.getNodeData().getProperties().addProperty( new Property( ref, value, "", "xsd:string", to ) );
    }

    private static void put( final PhylogenyNode n, final String ref, final String value ) {
        put( n, ref, value, AppliesTo.NODE );
    }

    private static void drop( final PhylogenyNode n, final String ref ) {
        final PropertiesList was = n.getNodeData().getProperties();
        final PropertiesList now = new PropertiesList();
        if ( was != null ) {
            for ( final Property p : was.getProperties() ) {
                if ( !p.getRef().equals( ref ) ) {
                    now.addProperty( p );
                }
            }
        }
        n.getNodeData().setProperties( now );
    }

    private static SearchField field( final Phylogeny p, final String label ) {
        for ( final SearchField f : SearchField.availableFields( p ) ) {
            if ( f.label().equals( label ) ) {
                return f;
            }
        }
        throw new IllegalArgumentException( "no field " + label );
    }

    private static String names( final Set<PhylogenyNode> nodes ) {
        final TreeSet<String> out = new TreeSet<>();
        for ( final PhylogenyNode n : nodes ) {
            out.add( n.getName() );
        }
        return String.join( ",", out );
    }

    private static String tips( final Phylogeny p, final String label, final SearchMode mode, final String value ) {
        return names( SearchTips.tips( p, SearchTips.Query.of( field( p, label ), mode, value, null, false ) ) );
    }

    /** The tree of forester.js's search tests. */
    private static Phylogeny jsTree() throws Exception {
        final Phylogeny p = tree( "((A:0.1,B:0.2)AB:0.3,(C:0.15,D:0.25,E:0.05)CDE:0.4)Root;" );
        final Taxonomy a = new Taxonomy();
        a.setScientificName( "Homo sapiens" );
        a.setTaxonomyCode( "HUMAN" );
        a.setCommonName( "human" );
        p.getNode( "A" ).getNodeData().setTaxonomy( a );
        final Sequence sa = new Sequence();
        sa.setName( "Apaf-1" );
        p.getNode( "A" ).getNodeData().setSequence( sa );
        final Taxonomy b = new Taxonomy();
        b.setScientificName( "Mus musculus" );
        b.setTaxonomyCode( "MOUSE" );
        p.getNode( "B" ).getNodeData().setTaxonomy( b );
        put( p.getNode( "B" ), "x:Year", "2001" );
        put( p.getNode( "B" ), "x:Count", "5" );
        final Taxonomy c = new Taxonomy();
        c.setScientificName( "Felis catus" );
        p.getNode( "C" ).getNodeData().setTaxonomy( c );
        put( p.getNode( "C" ), "x:Count", "12" );
        final Sequence se = new Sequence();
        se.setName( "gamma kinase subunit" );
        p.getNode( "E" ).getNodeData().setSequence( se );
        p.getNode( "AB" ).getBranchData().addConfidence( new Confidence( 95, "bootstrap" ) );
        p.recalculateNumberOfExternalDescendants( true ); // as the program does on opening: the clade sizes
        return p;
    }

    private static void theRule() throws Exception {
        final Phylogeny p = jsTree();
        // a state, stated on ancestors too: AB is "Europe" above A (Europe) and B (Asia); CDE is "Europe" above C
        // (Asia) and D, E (nothing)
        put( p.getNode( "AB" ), "x:Region", "Europe" );
        put( p.getNode( "A" ), "x:Region", "Europe" );
        put( p.getNode( "B" ), "x:Region", "Asia" );
        put( p.getNode( "CDE" ), "x:Region", "Europe" );
        put( p.getNode( "C" ), "x:Region", "Asia" );
        // a taxon naming a clade, above tips stating their own species
        final Taxonomy t = new Taxonomy();
        t.setScientificName( "Euarchontoglires" );
        p.getNode( "AB" ).getNodeData().setTaxonomy( t );
        final String sci = SearchField.ofNdf( NDF.TaxonomyScientificName ).label();
        final String name = SearchField.ofNdf( NDF.NodeName ).label();
        final String any = SearchField.anyText().label();
        expect( "a state: the tips stating it, and the ones stating nothing under an ancestor that does",
                tips( p, "x:Region", SearchMode.CONTAINS, "Europe" ), "A,D,E" );
        expect( "... the same through Any Text", tips( p, any, SearchMode.CONTAINS, "Europe" ), "A,D,E" );
        expect( "... Asia: its two tips, no ancestor involved", tips( p, "x:Region", SearchMode.CONTAINS, "Asia" ), "B,C" );
        expect( "a clade by its name: every tip of it", tips( p, name, SearchMode.CONTAINS, "CDE" ), "C,D,E" );
        expect( "... through Any Text", tips( p, any, SearchMode.CONTAINS, "CDE" ), "C,D,E" );
        expect( "a clade by its taxon, above tips stating their species", tips( p, sci, SearchMode.CONTAINS, "Euarchonto" ), "A,B" );
        expect( "... through Any Text", tips( p, any, SearchMode.CONTAINS, "Euarchonto" ), "A,B" );
        expect( "a named clade beside a stray tip hit: both", tips( p, any, SearchMode.CONTAINS, "CDE,sapiens" ), "A,C,D,E" );
        expect( "a state and a tip elsewhere", tips( p, any, SearchMode.CONTAINS, "Asia,sapiens" ), "A,B,C" );
        expect( "terms found only in a name and a state together: the node names its clade",
                tips( p, any, SearchMode.CONTAINS, "AB+Europe" ), "A,B" );
        expect( "a clade by its size", tips( p, SearchField.cladeSize().label(), SearchMode.EQ, "3" ), "C,D,E" );
        expect( "a support value: the tips carry none", tips( p, SearchField.confidence().label(), SearchMode.GE, "90" ), "A,B" );
        expect( "a branch length: the clade on that branch", tips( p, SearchField.branchLength().label(), SearchMode.GE, "0.35" ), "C,D,E" );
        expect( "a depth: the clades there", tips( p, SearchField.depth().label(), SearchMode.EQ, "1" ), "A,B,C,D,E" );
        // a state ends at a nearer ancestor stating another: the root says Europe, CDE now Asia
        put( p.getRoot(), "x:Region", "Europe" );
        drop( p.getNode( "CDE" ), "x:Region" );
        put( p.getNode( "CDE" ), "x:Region", "Asia" );
        expect( "a nearer ancestor stating another value ends the claim", tips( p, "x:Region", SearchMode.CONTAINS, "Europe" ), "A" );
        expect( "... and makes its own", tips( p, "x:Region", SearchMode.CONTAINS, "Asia" ), "B,C,D,E" );
        drop( p.getNode( "CDE" ), "x:Region" );
        put( p.getNode( "CDE" ), "x:Region", "Europe" );
        drop( p.getRoot(), "x:Region" );
        // a reconstruction's companion field, on ancestors only: the tips stating the trait have spoken
        put( p.getNode( "CDE" ), "x:Region_set", "{Europe,Asia}" );
        expect( "a trait's set of states on an ancestor claims no tip stating the trait",
                tips( p, "x:Region_set", SearchMode.CONTAINS, "Asia" ), "D,E" );
        expect( "... through Any Text: the Asia tips, and the two silent in both", tips( p, any, SearchMode.CONTAINS, "Asia" ), "B,C,D,E" );
        drop( p.getNode( "CDE" ), "x:Region_set" );
        // ... and under the names Nextstrain's own files use for them
        put( p.getNode( "CDE" ), "x:Region_confidence", "Europe 0.6, Asia 0.4" );
        expect( "X_confidence is a companion of X", tips( p, "x:Region_confidence", SearchMode.CONTAINS, "Asia" ), "D,E" );
        drop( p.getNode( "CDE" ), "x:Region_confidence" );
        put( p.getNode( "CDE" ), "x:Region_entropy", "0.67" );
        expect( "X_entropy is a companion of X",
                names( SearchTips.tips( p, SearchTips.Query.of( SearchField.property( "x:Region_entropy", true ), SearchMode.GE, "0.5", null, false ) ) ),
                "D,E" );
        drop( p.getNode( "CDE" ), "x:Region_entropy" );
        check( "x:Region".equals( SearchField.property( "x:Region_confidence", false ).companionOf() )
                && "location".equals( SearchField.property( "location.entropy", true ).companionOf() ), "the companions Nextstrain names" );
        check( "x:Region".equals( SearchField.property( "x:Region_set", false ).companionOf() )
                && "x:Region".equals( SearchField.property( "x:Region_set_prob", false ).companionOf() )
                && "location".equals( SearchField.property( "location.set.prob", false ).companionOf() )
                && "location".equals( SearchField.property( "location.prob", false ).companionOf() )
                && ( SearchField.property( "x:Region", false ).companionOf() == null )
                && ( SearchField.ofNdf( NDF.NodeName ).companionOf() == null ), "the companions of a trait, by name" );
        // an AND across two state fields is no clade, whatever the node is called
        put( p.getNode( "CDE" ), "x:Host", "cow" );
        put( p.getNode( "C" ), "x:Host", "pig" );
        expect( "terms found in two state fields together: only the tips silent in one",
                tips( p, any, SearchMode.CONTAINS, "Europe+cow" ), "D,E" );
        put( p.getNode( "D" ), "x:Region", "Asia" );
        put( p.getNode( "D" ), "x:Host", "pig" );
        expect( "... and not a tip stating both otherwise", tips( p, any, SearchMode.CONTAINS, "Europe+cow" ), "E" );
        expect( "no hit", tips( p, any, SearchMode.CONTAINS, "zebra" ), "" );
        // which fields name a clade
        check( SearchField.ofNdf( NDF.NodeName ).namesClade() && SearchField.ofNdf( NDF.TaxonomyCode ).namesClade()
                && SearchField.ofNdf( NDF.TaxonomicLineage ).namesClade() && SearchField.branchEvents().namesClade()
                && SearchField.branchLength().namesClade() && SearchField.confidence().namesClade()
                && SearchField.cladeSize().namesClade() && SearchField.numChildren().namesClade()
                && SearchField.depth().namesClade() && SearchField.distanceToRoot().namesClade()
                && SearchField.nodeType().namesClade(), "the name, a taxon, an event and a node's own numbers name its clade" );
        check( !SearchField.property( "x:Region", false ).namesClade() && !SearchField.property( "x:n", true ).namesClade()
                && !SearchField.ofNdf( NDF.SequenceName ).namesClade() && !SearchField.ofNdf( NDF.GeneName ).namesClade()
                && !SearchField.ofNdf( NDF.Domain ).namesClade() && !SearchField.ofNdf( NDF.Annotation ).namesClade()
                && !SearchField.ofNdf( NDF.MolecularSequence ).namesClade(), "a metadata or sequence field states a state" );
    }

    private static void branchEvents() throws Exception {
        final Phylogeny p = tree( "(((A:1,B:1)W:1,C:2)X:1,(D:1,E:1)Y:1)r;" );
        final String ev = "aptx:branch_event";
        put( p.getNode( "A" ), ev, "nuc:A1G", AppliesTo.PARENT_BRANCH );
        put( p.getNode( "W" ), ev, "S:D614G", AppliesTo.PARENT_BRANCH );
        put( p.getNode( "W" ), ev, " nuc:C2T ", AppliesTo.PARENT_BRANCH );
        put( p.getNode( "Y" ), ev, "S:N501Y", AppliesTo.PARENT_BRANCH );
        put( p.getNode( "D" ), ev, "S:D614G", AppliesTo.PARENT_BRANCH );
        put( p.getNode( "C" ), "x:Host", "bat" );
        final String events = SearchField.branchEvents().label();
        final String any = SearchField.anyText().label();
        expect( "the clade under the branch, and the tip stating it itself", tips( p, events, SearchMode.CONTAINS, "D614G" ), "A,B,D" );
        expect( "A has events of its own and is still under W's", tips( p, events, SearchMode.CONTAINS, "C2T" ), "A,B" );
        expect( "through Any Text the same", tips( p, any, SearchMode.CONTAINS, "D614G" ), "A,B,D" );
        expect( "a tip's own event is the tip alone", tips( p, events, SearchMode.CONTAINS, "A1G" ), "A" );
        expect( "a whole clade", tips( p, events, SearchMode.CONTAINS, "N501Y" ), "D,E" );
        expect( "two on one branch", tips( p, events, SearchMode.CONTAINS, "D614G+C2T" ), "A,B" );
        expect( "no hit", tips( p, events, SearchMode.CONTAINS, "E484K" ), "" );
        // a found clade is shown whole, whatever is found inside it: X by its name, and W inside it by a state that
        // its tip A states otherwise
        put( p.getNode( "W" ), "x:Host", "bat" );
        put( p.getNode( "A" ), "x:Host", "cat" );
        expect( "fixture: the state alone stands for the silent tip only", tips( p, any, SearchMode.CONTAINS, "bat" ), "B,C" );
        expect( "a clade found by its name is whole, a state found inside it too", tips( p, any, SearchMode.CONTAINS, "X,bat" ), "A,B,C" );
    }

    private static void queries() throws Exception {
        final Phylogeny p = jsTree();
        final SearchField any = SearchField.anyText();
        check( SearchTips.Query.of( any, SearchMode.CONTAINS, "", null, false ) == null, "nothing asked" );
        check( SearchTips.Query.of( any, SearchMode.CONTAINS, " , ,", null, false ) == null, "separators alone ask nothing" );
        check( SearchTips.Query.of( null, SearchMode.CONTAINS, "a", null, false ) == null, "no field" );
        check( SearchTips.Query.of( any, SearchMode.EQ, "1", null, false ) == null, "a numeric mode on a text field" );
        check( SearchTips.Query.of( SearchField.branchLength(), SearchMode.GE, "x", null, false ) == null, "no number" );
        check( SearchTips.Query.of( SearchField.branchLength(), SearchMode.RANGE, "0.1", "", false ) == null, "half a range" );
        check( SearchTips.tips( p, null ).isEmpty() && SearchTips.tips( null, SearchTips.Query.of( any, SearchMode.CONTAINS, "A", null, false ) ).isEmpty(),
               "no query, no tree: no tip" );
        expect( "a range", names( SearchTips.tips( p, SearchTips.Query.of( SearchField.branchLength(), SearchMode.RANGE, "0.14", "0.26", false ) ) ), "B,C,D" );
        expect( "Match Case off", names( SearchTips.tips( p, SearchTips.Query.of( any, SearchMode.CONTAINS, "homo", null, false ) ) ), "A" );
        expect( "Match Case on", names( SearchTips.tips( p, SearchTips.Query.of( any, SearchMode.CONTAINS, "homo", null, true ) ) ), "" );
        expect( "a regular expression is not taken apart at ',' or '+'",
                names( SearchTips.tips( p, SearchTips.Query.of( any, SearchMode.REGEX, "^(Homo|Mus) [a-z]{3,8}$", null, false ) ) ), "A,B" );
        expect( "a comma: either", names( SearchTips.tips( p, SearchTips.Query.of( any, SearchMode.CONTAINS, "Homo, Felis", null, false ) ) ), "A,C" );
        expect( "a plus: both, in any of the node's fields", names( SearchTips.tips( p, SearchTips.Query.of( any, SearchMode.CONTAINS, "Homo+Apaf", null, false ) ) ), "A" );
    }

    private static Set<PhylogenyNode> set( final Phylogeny p, final String... names ) {
        final Set<PhylogenyNode> s = Collections.newSetFromMap( new IdentityHashMap<PhylogenyNode, Boolean>() );
        for ( final String n : names ) {
            s.add( p.getNode( n ) );
        }
        return s;
    }

    /** The tips reached from the root, in order, with a '*' after a node left with one child on the way. */
    private static String shape( final Phylogeny p ) {
        final StringBuilder sb = new StringBuilder();
        write( p.getRoot(), sb );
        return sb.toString();
    }

    private static void write( final PhylogenyNode n, final StringBuilder sb ) {
        if ( n.isExternal() ) {
            sb.append( n.getName() );
            return;
        }
        sb.append( '(' );
        for ( int i = 0; i < n.getNumberOfDescendants(); ++i ) {
            if ( i > 0 ) {
                sb.append( ',' );
            }
            write( n.getChildNode( i ), sb );
        }
        sb.append( ')' ).append( n.getName() );
    }

    private static void narrowing() throws Exception {
        final Phylogeny p = jsTree();
        final String whole = "((A,B)AB,(C,D,E)CDE)Root";
        expect( "fixture", shape( p ), whole );
        final PhylogenyNode b = p.getNode( "B" ), ab = p.getNode( "AB" ), c = p.getNode( "C" ), cde = p.getNode( "CDE" );
        check( TipFilter.countTips( p ) == 5, "five tips" );
        check( ( TipFilter.narrow( p, set( p ) ) == null ) && ( TipFilter.narrow( p, null ) == null ), "no tip asked for: no narrowing" );
        check( TipFilter.narrow( p, set( p, "A", "B", "C", "D", "E" ) ) == null, "every tip asked for: nothing to take out" );
        check( TipFilter.narrow( p, set( p, "AB" ) ) == null, "an internal node is no tip" );
        expect( "... and the tree is untouched", shape( p ), whole );
        final TipFilter f = TipFilter.narrow( p, set( p, "A", "D" ) );
        check( ( f != null ) && f.isNarrowed() && ( f.shown() == 2 ) && ( f.total() == 5 ) && ( f.root() == p.getRoot() ), "two of five" );
        expect( "the tips shown, each clade drawn straight through", shape( p ), "((A)AB,(D)CDE)Root" );
        check( ( b.getParent() == ab ) && ( c.getParent() == cde ), "a tip taken out still names its parent" );
        check( p.getNode( "A" ).getDistanceToParent() == 0.1 && ab.getDistanceToParent() == 0.3, "the lengths are as they were" );
        p.externalNodesHaveChanged();
        check( TipFilter.countTips( p ) == 2, "the tree has two tips now" );
        f.lift();
        check( !f.isNarrowed(), "lifted" );
        expect( "lifted: the tree as it was, in its order", shape( p ), whole );
        f.narrowAgain();
        expect( "narrowed again, the same", shape( p ), "((A)AB,(D)CDE)Root" );
        f.lift();
        f.lift();
        expect( "lifting twice changes nothing", shape( p ), whole );
        // one whole clade gone: only its parent is narrowed
        final TipFilter g = TipFilter.narrow( p, set( p, "C", "D", "E" ) );
        expect( "a clade taken out whole", shape( p ), "((C,D,E)CDE)Root" );
        final TipFilter g2 = TipFilter.narrow( p, set( p, "C", "D" ) );
        expect( "narrowing a narrowed tree narrows what is left", shape( p ), "((C,D)CDE)Root" );
        g2.lift();
        g.lift();
        expect( "... and both lifts, inner first, give the tree back", shape( p ), whole );
        final TipFilter h1 = TipFilter.narrow( p, set( p, "A", "D" ) );
        h1.lift();
        final TipFilter h2 = TipFilter.narrow( p, set( p, "A", "D" ) );
        h2.lift();
        final TipFilter h3 = TipFilter.narrow( p, set( p, "A", "E" ) );
        h3.lift();
        check( h1.sameAs( h2 ) && h2.sameAs( h1 ) && !h1.sameAs( h3 ) && !h1.sameAs( null ), "the same narrowing is known as the same" );
        expect( "after all of it", shape( p ), whole );
    }

    /** A tree changed while it was narrowed gets what was taken out back, not its old lists. */
    private static void liftAfterChanges() throws Exception {
        Phylogeny p = jsTree();
        TipFilter f = TipFilter.narrow( p, set( p, "A", "C", "E" ) );
        expect( "fixture", shape( p ), "((A)AB,(C,E)CDE)Root" );
        final PhylogenyNode cde = p.getNode( "CDE" );
        final List<PhylogenyNode> kids = new ArrayList<>( cde.getDescendants() );
        Collections.reverse( kids );
        cde.getDescendants().clear();
        cde.getDescendants().addAll( kids );
        f.lift();
        expect( "children that changed places keep them, the one taken out follows", shape( p ), "((A,B)AB,(E,C,D)CDE)Root" );
        // a tip taken out that an edit has given to another node meanwhile stays there
        p = jsTree();
        final PhylogenyNode b = p.getNode( "B" );
        final PhylogenyNode cde1 = p.getNode( "CDE" );
        f = TipFilter.narrow( p, set( p, "A", "C", "E" ) );
        cde1.getDescendants().add( b );
        b.setParent( cde1 );
        f.lift();
        expect( "a tip moved while it was held back is where it was moved to, once", shape( p ), "((A)AB,(C,E,B,D)CDE)Root" );
        // ... and one an edit has put back into its parent's list is not put there twice
        p = jsTree();
        final PhylogenyNode d = p.getNode( "D" );
        final PhylogenyNode cde2 = p.getNode( "CDE" );
        f = TipFilter.narrow( p, set( p, "A", "C", "E" ) );
        cde2.getDescendants().add( 0, d );
        f.lift();
        expect( "a tip put back by hand is there once", shape( p ), "((A,B)AB,(D,C,E)CDE)Root" );
        // ... both at once: the children of CDE changed places, and D went to AB
        p = jsTree();
        final PhylogenyNode d3 = p.getNode( "D" );
        final PhylogenyNode ab3 = p.getNode( "AB" );
        final PhylogenyNode cde3 = p.getNode( "CDE" );
        f = TipFilter.narrow( p, set( p, "A", "C", "E" ) );
        Collections.reverse( cde3.getDescendants() );
        ab3.getDescendants().add( d3 );
        d3.setParent( ab3 );
        f.lift();
        expect( "a tip moved away from a node whose children changed stays away", shape( p ), "((A,D,B)AB,(E,C)CDE)Root" );
        // a re-rooting nobody announced: every tip is there afterwards, once
        p = jsTree();
        f = TipFilter.narrow( p, set( p, "A", "C", "E" ) );
        p.reRoot( p.getNode( "C" ) );
        f.lift();
        p.externalNodesHaveChanged();
        p.clearHashIdToNodeMap();
        final List<String> names = new ArrayList<>();
        for ( final PhylogenyNodeIterator it = p.iteratorExternalForward(); it.hasNext(); ) {
            names.add( it.next().getName() );
        }
        Collections.sort( names );
        expect( "re-rooted while narrowed, then lifted: five tips, each once", String.join( ",", names ), "A,B,C,D,E" );
        for ( final PhylogenyNodeIterator it = p.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            for ( final PhylogenyNode kid : n.getDescendants() ) {
                check( kid.getParent() == n, "after the lift every child names its parent: " + kid.getName() );
            }
        }
    }
}
