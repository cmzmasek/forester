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

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Deque;
import java.util.HashMap;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.util.ForesterUtil;

/**
 * The TIPS a search speaks for: what "Show Only Matches" shows. As forester.js's {@code searchTips}.
 * <p>
 * A TIP SPEAKS FOR ITSELF; AN ANCESTOR SPEAKS ONLY FOR THE TIPS THAT SAY NOTHING. A tip that is a hit is in. A hit
 * on an internal node is one of two things, and the FIELD it was found in says which
 * ({@link SearchField#namesClade()}):
 * <ul>
 * <li>a field that names the clade (the name, a taxon, an event on the branch, a number of the node's own): every
 * tip below is in, whatever the tips call themselves (a genus above tips stating their species);
 * <li>any other field (a host, a region: a state, which a file may state or reconstruct on ancestors too): the
 * node stands only for the tips below that carry NOTHING in that field. A tip stating another value is out: an
 * ancestor placed in Europe above tips sampled in Asia shows no Asian tip.
 * </ul>
 * A state reaches a silent tip from its NEAREST ancestor stating one: an internal node on the way that states
 * another value ends the claim. "Any Text" is taken apart into the fields it reads: the ones the internal node
 * matches in on their own, or, where only several together match (an AND across fields), the ones a term was found
 * in. Inverse is the caller's: there the tips among the found nodes alone count.
 */
final class SearchTips {

    private SearchTips() {
    }

    /**
     * What one search box asks, taken apart as the search itself takes it apart ({@code ControlPanel.runSearch}):
     * for a text field ',' separates alternatives and '+' the terms that must all be found (not in a regular
     * expression); for a numeric field one comparison.
     */
    static final class Query {

        private final SearchField                                         _field;
        private final SearchMode                                          _mode;
        private final boolean                                             _case_sensitive;
        private final String                                              _high;
        private final List<List<String>>                                  _terms;
        private final IdentityHashMap<SearchField, List<List<SearchSpec>>> _specs = new IdentityHashMap<>();

        private Query( final SearchField field, final SearchMode mode, final boolean case_sensitive, final String high,
                       final List<List<String>> terms ) {
            _field = field;
            _mode = mode;
            _case_sensitive = case_sensitive;
            _high = high;
            _terms = terms;
        }

        /** Null where nothing is asked: no field or mode, a mode of the other kind, no term, a number that is none. */
        static Query of( final SearchField field, final SearchMode mode, final String value, final String range_high,
                         final boolean case_sensitive ) {
            if ( ( field == null ) || ( mode == null ) || ( field.isNumeric() != mode.isNumeric() ) ) {
                return null;
            }
            final String v = ( value == null ) ? "" : value.replaceAll( "\\s+", " " ).trim();
            final List<List<String>> terms = new ArrayList<>();
            if ( field.isNumeric() ) {
                final String hi = ( range_high == null ) ? "" : range_high.trim();
                final boolean low_ok = SearchMatcher.parseFiniteDouble( v ) != null;
                final boolean asked = ( mode == SearchMode.RANGE )
                        ? ( low_ok && ( SearchMatcher.parseFiniteDouble( hi ) != null ) ) : low_ok;
                if ( !asked ) {
                    return null;
                }
                terms.add( Collections.singletonList( v ) );
                return new Query( field, mode, false, hi.isEmpty() ? null : hi, terms );
            }
            final boolean splittable = mode != SearchMode.REGEX;
            final String[] ors = ( splittable && ( v.indexOf( ',' ) >= 0 ) ) ? v.split( ",+" ) : new String[] { v };
            for ( String or : ors ) {
                or = or.trim();
                if ( ForesterUtil.isEmpty( or ) ) {
                    continue;
                }
                final List<String> ands = new ArrayList<>();
                if ( splittable && ( or.indexOf( '+' ) > 0 ) ) {
                    for ( final String and : or.split( "\\++" ) ) {
                        if ( !ForesterUtil.isEmpty( and.trim() ) ) {
                            ands.add( and.trim() );
                        }
                    }
                }
                else {
                    ands.add( or );
                }
                if ( !ands.isEmpty() ) {
                    terms.add( ands );
                }
            }
            return terms.isEmpty() ? null : new Query( field, mode, case_sensitive, null, terms );
        }

        SearchField field() {
            return _field;
        }

        private List<List<SearchSpec>> specsFor( final SearchField f ) {
            List<List<SearchSpec>> specs = _specs.get( f );
            if ( specs == null ) {
                specs = new ArrayList<>();
                for ( final List<String> ands : _terms ) {
                    final List<SearchSpec> row = new ArrayList<>();
                    for ( final String term : ands ) {
                        row.add( new SearchSpec( f, _mode, term, _high, _case_sensitive, false ) );
                    }
                    specs.add( row );
                }
                _specs.put( f, specs );
            }
            return specs;
        }

        /** Whether {@code node} is a hit when the query is asked of {@code f} alone. */
        boolean test( final SearchField f, final PhylogenyNode node ) {
            if ( f.isNumeric() != _field.isNumeric() ) {
                return false;
            }
            for ( final List<SearchSpec> ands : specsFor( f ) ) {
                boolean all = true;
                for ( final SearchSpec spec : ands ) {
                    if ( !SearchMatcher.matchesPositive( spec, node ) ) {
                        all = false;
                        break;
                    }
                }
                if ( all ) {
                    return true;
                }
            }
            return false;
        }

        /** Whether any ONE term is found in {@code f} on {@code node}: the fields an AND across several was found in. */
        boolean anyTerm( final SearchField f, final PhylogenyNode node ) {
            if ( f.isNumeric() != _field.isNumeric() ) {
                return false;
            }
            for ( final List<SearchSpec> ands : specsFor( f ) ) {
                for ( final SearchSpec spec : ands ) {
                    if ( SearchMatcher.matchesPositive( spec, node ) ) {
                        return true;
                    }
                }
            }
            return false;
        }
    }

    /** The tips of {@code phy} the query speaks for, by identity ({@code PhylogenyNode.equals} is by value). */
    static Set<PhylogenyNode> tips( final Phylogeny phy, final Query q ) {
        final Set<PhylogenyNode> result = Collections.newSetFromMap( new IdentityHashMap<PhylogenyNode, Boolean>() );
        if ( ( phy == null ) || phy.isEmpty() || ( q == null ) ) {
            return result;
        }
        final SearchField field = q.field();
        final boolean any_text = field.kind() == SearchField.Kind.ANY_TEXT;
        final List<SearchField> fixed_parts = new ArrayList<>();
        final Map<String, SearchField> property_parts = new HashMap<>();
        if ( any_text ) {
            fixed_parts.addAll( SearchField.anyTextNdfParts() );
            fixed_parts.add( SearchField.branchEvents() );
        }
        else {
            fixed_parts.add( field );
        }
        final Deque<PhylogenyNode> nodes = new ArrayDeque<>();
        // per node: CLADE where an ancestor names its clade, else the fields its found ancestors speak in
        final Deque<List<SearchField>> claims = new ArrayDeque<>();
        nodes.push( phy.getRoot() );
        claims.push( NONE );
        while ( !nodes.isEmpty() ) {
            final PhylogenyNode n = nodes.pop();
            List<SearchField> above = claims.pop();
            final boolean hit = q.test( field, n );
            if ( n.isExternal() ) {
                boolean in = hit || ( above == CLADE );
                for ( int i = 0; !in && ( i < above.size() ); ++i ) {
                    in = silentIn( above.get( i ), n );
                }
                if ( in ) {
                    result.add( n );
                }
                continue;
            }
            List<SearchField> below = above;
            if ( ( above != CLADE ) && !above.isEmpty() ) {
                // a state claimed from above ends at a node stating another
                below = new ArrayList<>();
                for ( final SearchField f : above ) {
                    if ( !f.carries( n ) || q.test( f, n ) ) {
                        below.add( f );
                    }
                }
                above = below;
            }
            if ( hit && ( above != CLADE ) ) {
                final List<SearchField> parts = new ArrayList<>( fixed_parts );
                if ( any_text ) {
                    for ( final String ref : SearchField.anyTextPropertyRefs( n ) ) {
                        SearchField f = property_parts.get( ref );
                        if ( f == null ) {
                            f = SearchField.property( ref, false );
                            property_parts.put( ref, f );
                        }
                        parts.add( f );
                    }
                }
                List<SearchField> own = new ArrayList<>();
                for ( final SearchField f : parts ) {
                    if ( q.test( f, n ) ) {
                        own.add( f );
                    }
                }
                if ( own.isEmpty() ) {
                    for ( final SearchField f : parts ) {
                        if ( q.anyTerm( f, n ) ) {
                            own.add( f );
                        }
                    }
                }
                boolean clade = false;
                for ( final SearchField f : own ) {
                    clade |= f.namesClade();
                }
                if ( clade ) {
                    below = CLADE;
                }
                else {
                    final List<SearchField> more = new ArrayList<>( above );
                    for ( final SearchField f : own ) {
                        if ( !containsSame( above, f ) ) {
                            more.add( f );
                        }
                    }
                    below = more;
                }
            }
            final List<PhylogenyNode> kids = n.getDescendants();
            for ( int i = kids.size() - 1; i >= 0; --i ) {
                nodes.push( kids.get( i ) );
                claims.push( below );
            }
        }
        return result;
    }

    private static final List<SearchField> NONE  = Collections.emptyList();
    private static final List<SearchField> CLADE = Collections.unmodifiableList( new ArrayList<SearchField>() );

    private static boolean containsSame( final List<SearchField> fields, final SearchField f ) {
        for ( final SearchField g : fields ) {
            if ( g == f ) {
                return true;
            }
        }
        return false;
    }

    /** A tip says nothing in a field where it carries no value in it, nor in the trait the field is the companion of. */
    private static boolean silentIn( final SearchField f, final PhylogenyNode tip ) {
        if ( f.carries( tip ) ) {
            return false;
        }
        final String trait = f.companionOf();
        return ( trait == null ) || !SearchField.statesProperty( tip, trait );
    }
}
