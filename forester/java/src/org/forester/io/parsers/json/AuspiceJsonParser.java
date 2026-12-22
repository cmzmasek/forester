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

package org.forester.io.parsers.json;

import java.io.BufferedReader;
import java.io.IOException;
import java.math.BigDecimal;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Map;

import org.forester.io.parsers.PhylogenyParser;
import org.forester.io.parsers.util.BranchEvents;
import org.forester.io.parsers.util.ParserUtils;
import org.forester.io.parsers.util.PhylogenyParserException;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.Date;
import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.data.Property.AppliesTo;
import org.forester.util.ForesterUtil;

/**
 * Reads an <b>Auspice / Nextstrain v2</b> {@code dataset.json} (the modern single-file format) into a {@link Phylogeny},
 * mapping its per-node data onto forester's native model so Archaeopteryx's existing overlays light it up:
 * <ul>
 * <li>{@code node_attrs.num_date.value} &rarr; a {@code <date>} value (decimal year) &rarr; the Calendar time axis; its
 *     {@code .confidence [lo,hi]} &rarr; the date min/max &rarr; the Node Age bars/spindles.</li>
 * <li>{@code node_attrs.div} &rarr; a {@code nextstrain:div} property (the divergence measure, kept for a future
 *     time&harr;divergence view).</li>
 * <li>every discrete trait (country, region, clade_membership, host, ...) &rarr; a {@code nextstrain:<key>} node
 *     property (colour-by / annotation columns / search); its {@code .confidence {state:prob}} &rarr; a
 *     {@code nextstrain:<key>_set} + {@code _set_prob} pair &rarr; the Ancestral-State Pies.</li>
 * <li>{@code branch_attrs.labels.clade} &rarr; a {@code nextstrain:clade_label} property.</li>
 * <li>{@code branch_attrs.mutations} &rarr; one {@code aptx:branch_event} property per mutation, on the branch
 *     ({@code nuc:A123G}, {@code S:D614G}); see {@link BranchEvents}.</li>
 * </ul>
 * The default branch lengths are TIME (successive {@code num_date} differences). Deliberately NOT ingested: the map
 * ({@code geo_resolutions}), entropy ({@code genome_annotations}), and frequencies panels -- Archaeopteryx is a tree
 * viewer, not a phylodynamics dashboard. The generic JSON tokenising is done by {@link JsonParser}.
 */
public final class AuspiceJsonParser implements PhylogenyParser {

    /** Namespace for the node properties this parser writes (so Auspice traits are colour-able/searchable, and clearly
     *  distinguished from BEAST's {@code beast:} namespace). */
    public static final String  PREFIX = "nextstrain:";

    private Object              _source;

    @Override
    public void setSource( final Object source ) throws PhylogenyParserException, IOException {
        _source = source;
    }

    @Override
    public String getName() {
        return "Auspice/Nextstrain JSON parser";
    }

    @Override
    public Phylogeny[] parse() throws IOException {
        if ( _source == null ) {
            throw new IOException( "no source has been set" );
        }
        final Object root_value = JsonParser.parse( readSource( _source ) );
        final Map<String, Object> doc = asObject( root_value );
        if ( doc == null ) {
            throw new IOException( "not an Auspice dataset (the JSON root is not an object)" );
        }
        if ( !isAuspiceV2( doc ) ) {
            throw new IOException( "not an Auspice v2 dataset (expected \"version\":\"v2\" and a \"tree\" object, "
                    + "or the v2 shape: \"meta\" + a \"tree\" whose root has \"node_attrs\")" );
        }
        final Phylogeny phy = new Phylogeny();
        final PhylogenyNode root = buildNode( asObject( doc.get( "tree" ) ) );
        phy.setRoot( root );
        phy.setRooted( true );
        final Map<String, Object> meta = asObject( doc.get( "meta" ) );
        if ( meta != null ) {
            final String title = asString( meta.get( "title" ) );
            if ( !ForesterUtil.isEmpty( title ) ) {
                phy.setName( title );
            }
        }
        // A build has no branch lengths of its own: they are made here, from ONE of the two metrics it states. It
        // opens in the metric it states COMPLETELY (joint rule, 2026-09-29) -- time when every node states a
        // num_date, else divergence when every node states a div -- so that no branch opens at 0 for want of a
        // number. Every real build seen states num_date on every node or on none, and div on every node; a build
        // that states neither completely opens as it always did (time if it has any date).
        final boolean time_resolved = everyNode( root, true ) || ( !everyNode( root, false ) && hasAnyDate( root ) );
        if ( time_resolved ) {
            setTimeBranchLengths( root, null ); // default view = time (num_date deltas); divergence kept as a property
        }
        else {
            // a divergence-only Auspice build carries no num_date on any node (only the cumulative "div"); fall back to
            // div deltas as the branch lengths so the tree still lays out with meaningful lengths instead of a cladogram
            setDivBranchLengths( root, null );
        }
        // A TIP keeps its date interval too. It used to be dropped here, because a tip interval auto-enabled the
        // Fossil Range Bars (a geologic concept) on a viral tree -- a display side effect paid for by throwing data
        // away, and real data: a sample dated only to the month or the year carries a genuine interval (2347 of
        // 3863 tips of a Nextstrain dengue build). The display now knows the difference instead: on calendar time a
        // tip interval is a sampling-date uncertainty for the Node Age Bars, never a fossil range
        // (AptxUtil.isHasFossilRanges / TreePanel.isSampledTipWithDateUncertainty). Christian, 2026-09-17.
        phy.setDistanceUnit( time_resolved ? "year" : "subs/site" );
        phy.externalNodesHaveChanged();
        return new Phylogeny[] { phy };
    }

    /** Recursively build a node (and its subtree) from an Auspice tree-node object. */
    private static PhylogenyNode buildNode( final Map<String, Object> jn ) {
        final PhylogenyNode node = new PhylogenyNode();
        final String name = asString( jn.get( "name" ) );
        if ( !ForesterUtil.isEmpty( name ) ) {
            node.setName( name );
        }
        final Map<String, Object> attrs = asObject( jn.get( "node_attrs" ) );
        if ( attrs != null ) {
            applyNodeAttrs( node, attrs );
        }
        final Map<String, Object> battrs = asObject( jn.get( "branch_attrs" ) );
        if ( battrs != null ) {
            final Map<String, Object> labels = asObject( battrs.get( "labels" ) );
            if ( labels != null ) {
                final String clade = asString( labels.get( "clade" ) );
                if ( !ForesterUtil.isEmpty( clade ) ) {
                    addProperty( node, PREFIX + "clade_label", clade );
                }
            }
            addMutations( node, asObject( battrs.get( "mutations" ) ) );
        }
        final List<Object> children = asArray( jn.get( "children" ) );
        if ( children != null ) {
            for ( final Object c : children ) {
                final Map<String, Object> cj = asObject( c );
                if ( cj != null ) {
                    node.addAsChild( buildNode( cj ) );
                }
            }
        }
        return node;
    }

    /** The v2 stamp, PRESENT OR IMPLIED. A dataset that states its version must state "v2" (v1 is another schema).
     *  One that states none -- TreeTime's auspice_tree.json, its only output with full-precision dates -- is taken
     *  for v2 by its shape: a "meta" object beside a "tree" object whose root carries "node_attrs". Arbitrary JSON
     *  still fails with a clear message. */
    static boolean isAuspiceV2( final Map<String, Object> doc ) {
        final Map<String, Object> tree = asObject( doc.get( "tree" ) );
        if ( tree == null ) {
            return false;
        }
        if ( doc.containsKey( "version" ) ) {
            return "v2".equals( doc.get( "version" ) );
        }
        return ( asObject( doc.get( "meta" ) ) != null ) && ( asObject( tree.get( "node_attrs" ) ) != null );
    }

    private static void applyNodeAttrs( final PhylogenyNode node, final Map<String, Object> attrs ) {
        for ( final Map.Entry<String, Object> e : attrs.entrySet() ) {
            final String key = e.getKey();
            final Object val = e.getValue();
            if ( "num_date".equals( key ) ) {
                final Map<String, Object> nd = asObject( val );
                applyNumDate( node, nd ); // the <date> (calendar axis + node-age spindles)
                // ALSO expose the point date as a numeric property, so the sampling date can drive "Color by" (a date
                // gradient -- the classic Nextstrain "colour by date" view), search, and annotation columns
                if ( nd != null ) {
                    final Double v = asDouble( nd.get( "value" ) );
                    if ( v != null ) {
                        addProperty( node, PREFIX + "num_date", numberToString( v ) );
                    }
                }
            }
            else if ( "div".equals( key ) ) {
                final Double d = asDouble( val ); // div is a bare number (cumulative divergence from the root)
                if ( d != null ) {
                    addProperty( node, PREFIX + "div", numberToString( d ) );
                }
            }
            else {
                final Map<String, Object> obj = asObject( val );
                if ( obj != null ) {
                    // a discrete trait: {value, confidence{state:prob}, entropy}
                    final Object v = obj.get( "value" );
                    if ( isScalar( v ) ) {
                        addProperty( node, PREFIX + key, scalarToString( v ) );
                    }
                    final Map<String, Object> conf = asObject( obj.get( "confidence" ) );
                    if ( conf != null ) {
                        applyTraitConfidence( node, key, conf );
                    }
                }
                else if ( isScalar( val ) ) {
                    addProperty( node, PREFIX + key, scalarToString( val ) ); // a bare attr (accession, url, ...)
                }
                // a nested object without a "value" (e.g. author) -> not ingested in this cut
            }
        }
    }

    private static void applyNumDate( final PhylogenyNode node, final Map<String, Object> nd ) {
        if ( nd == null ) {
            return;
        }
        final Double value = asDouble( nd.get( "value" ) );
        if ( value == null ) {
            return;
        }
        BigDecimal min = null;
        BigDecimal max = null;
        final List<Object> conf = asArray( nd.get( "confidence" ) ); // [earlier, later] decimal years
        if ( ( conf != null ) && ( conf.size() == 2 ) ) {
            final Double lo = asDouble( conf.get( 0 ) );
            final Double hi = asDouble( conf.get( 1 ) );
            if ( lo != null ) {
                min = BigDecimal.valueOf( lo );
            }
            if ( hi != null ) {
                max = BigDecimal.valueOf( hi );
            }
        }
        node.getNodeData().setDate( new Date( "", BigDecimal.valueOf( value ), min, max, "year" ) );
    }

    /** Store a discrete trait's posterior distribution as the {@code nextstrain:<trait>_set} + {@code _set_prob} pair
     *  (the same brace-list shape the ancestral-state pie renderer reads), so the pies come essentially for free. */
    private static void applyTraitConfidence( final PhylogenyNode node, final String trait,
                                              final Map<String, Object> conf ) {
        final StringBuilder states = new StringBuilder();
        final StringBuilder probs = new StringBuilder();
        int n = 0;
        for ( final Map.Entry<String, Object> e : conf.entrySet() ) {
            final Double p = asDouble( e.getValue() );
            if ( ( p == null ) || ForesterUtil.isEmpty( e.getKey() ) ) {
                continue;
            }
            if ( n++ > 0 ) {
                states.append( ',' );
                probs.append( ',' );
            }
            // quote the state name so a comma/space in it (e.g. "Korea, Republic of") does not corrupt the brace list
            // (parseBraceList unquotes); drop any embedded double-quote (rare) so the quoting stays well-formed
            states.append( '"' ).append( e.getKey().replace( "\"", "" ) ).append( '"' );
            probs.append( numberToString( p ) );
        }
        if ( n > 0 ) {
            addProperty( node, PREFIX + trait + "_set", "{" + states + "}" );
            addProperty( node, PREFIX + trait + "_set_prob", "{" + probs + "}" );
        }
    }

    /** Branch lengths = successive {@code num_date} differences (a time tree), SIGNED: a node dated BEFORE its parent
     *  (real builds have them: 29 of the 5387 branches of a measles build) gets a negative length, so that the
     *  lengths from the root add up to each node's own date, and the tree opens with the lengths the Time | Div
     *  switch gives it back. (They were clamped at 0. The window DRAWS a negative length at 0 either way.) Root
     *  length is 0, and a node whose date (or whose parent's) is absent gets a 0-length branch (on well-formed
     *  Auspice output every node carries num_date, so that is defensive, not the normal path). */
    private static void setTimeBranchLengths( final PhylogenyNode node, final Double parent_date ) {
        final Double d = nodeDate( node );
        if ( !node.isRoot() && ( parent_date != null ) && ( d != null ) ) {
            node.setDistanceToParent( d - parent_date );
        }
        else {
            node.setDistanceToParent( 0.0 );
        }
        for ( int i = 0; i < node.getNumberOfDescendants(); ++i ) {
            setTimeBranchLengths( node.getChildNode( i ), d );
        }
    }

    private static Double nodeDate( final PhylogenyNode node ) {
        if ( ( node.getNodeData().getDate() != null ) && ( node.getNodeData().getDate().getValue() != null ) ) {
            return node.getNodeData().getDate().getValue().doubleValue();
        }
        return null;
    }

    /** True if EVERY node of the subtree states the metric: a {@code num_date} ({@code date}) or a {@code div}. */
    private static boolean everyNode( final PhylogenyNode node, final boolean date ) {
        if ( ( date ? nodeDate( node ) : nodeDiv( node ) ) == null ) {
            return false;
        }
        for ( int i = 0; i < node.getNumberOfDescendants(); ++i ) {
            if ( !everyNode( node.getChildNode( i ), date ) ) {
                return false;
            }
        }
        return true;
    }

    /** True if any node in the subtree carries a {@code num_date} value (a time-resolved build); false for a
     *  divergence-only build (no node has a date). */
    private static boolean hasAnyDate( final PhylogenyNode node ) {
        if ( nodeDate( node ) != null ) {
            return true;
        }
        for ( int i = 0; i < node.getNumberOfDescendants(); ++i ) {
            if ( hasAnyDate( node.getChildNode( i ) ) ) {
                return true;
            }
        }
        return false;
    }

    // ---- reusable public API for the time<->divergence display toggle (Increment 2) ------------------------------
    // Both metrics are RETAINED on the tree after parsing (the <date> values + the nextstrain:div properties), so a
    // view can rewrite the branch lengths from EITHER at any time -- a lossless, reversible display mode. These reuse
    // the exact same recompute the parser itself uses, so the toggle can never drift from the loaded default.

    /** Rewrite every branch length from the retained {@code num_date} values (the TIME view -- successive date
     *  differences; root length 0). Reversible; nothing is lost (the {@code <date>} values are retained). */
    public static void applyTimeBranchLengths( final Phylogeny phy ) {
        if ( ( phy != null ) && !phy.isEmpty() ) {
            setTimeBranchLengths( phy.getRoot(), null );
        }
    }

    /** Rewrite every branch length from the retained {@code nextstrain:div} properties (the DIVERGENCE view --
     *  successive div differences; root length 0). Reversible; nothing is lost (the div properties are retained). */
    public static void applyDivergenceBranchLengths( final Phylogeny phy ) {
        if ( ( phy != null ) && !phy.isEmpty() ) {
            setDivBranchLengths( phy.getRoot(), null );
        }
    }

    /** True if EVERY node of the tree states BOTH a {@code num_date} and a {@code nextstrain:div}, so that both
     *  layouts can state every branch (the joint rule; "any" of each, until 2026-09-29). The window itself asks
     *  {@code BranchLengthLayout}, which knows the clock-rate trees too. */
    public static boolean hasTimeAndDivergence( final Phylogeny phy ) {
        return ( phy != null ) && !phy.isEmpty() && ( phy.getRoot().getNumberOfDescendants() > 0 )
                && everyNode( phy.getRoot(), true ) && everyNode( phy.getRoot(), false );
    }

    /** Branch lengths from the cumulative {@code nextstrain:div} property (successive differences, a divergence tree);
     *  root length is 0, and a node whose div (or whose parent's) is absent gets a 0-length branch -- the same
     *  defensive completeness as {@link #setTimeBranchLengths} so a toggle never leaves a stale cross-scale length. */
    private static void setDivBranchLengths( final PhylogenyNode node, final Double parent_div ) {
        final Double d = nodeDiv( node );
        if ( !node.isRoot() && ( parent_div != null ) && ( d != null ) ) {
            node.setDistanceToParent( Math.max( 0.0, d - parent_div ) ); // clamp a (spurious) negative branch to 0
        }
        else {
            node.setDistanceToParent( 0.0 );
        }
        for ( int i = 0; i < node.getNumberOfDescendants(); ++i ) {
            setDivBranchLengths( node.getChildNode( i ), d );
        }
    }

    private static Double nodeDiv( final PhylogenyNode node ) {
        final PropertiesList pl = node.getNodeData().getProperties();
        if ( pl != null ) {
            for ( final Property p : pl.getProperties() ) {
                if ( ( PREFIX + "div" ).equals( p.getRef() ) ) {
                    try {
                        return Double.valueOf( p.getValue() );
                    }
                    catch ( final NumberFormatException e ) {
                        return null;
                    }
                }
            }
        }
        return null;
    }

    /**
     * {@code branch_attrs.mutations = {"nuc": [...], "<gene>": [...]}}: each mutation becomes one branch event
     * "<key>:<mutation>" (the key as the file writes it), after the node's other properties. The GENE keys first,
     * in code-unit order (a JSON object's own order is not something two parsers are sure to share), "nuc" last;
     * a list in its own order. Skipped: a key whose value is no list, an entry that is no text or is empty once
     * trimmed. Nothing else is judged. Joint with Archaeopteryx.js (see {@link BranchEvents}).
     */
    private static void addMutations( final PhylogenyNode node, final Map<String, Object> mutations ) {
        if ( mutations == null ) {
            return;
        }
        final List<String> keys = new ArrayList<String>();
        for( final String key : mutations.keySet() ) {
            if ( !key.equals( "nuc" ) ) {
                keys.add( key );
            }
        }
        Collections.sort( keys );
        if ( mutations.containsKey( "nuc" ) ) {
            keys.add( "nuc" );
        }
        for( final String key : keys ) {
            final List<Object> list = asArray( mutations.get( key ) );
            if ( list == null ) {
                continue;
            }
            for( final Object entry : list ) {
                if ( ( entry instanceof String ) && !( ( String ) entry ).trim().isEmpty() ) {
                    BranchEvents.add( node, key + ":" + ( ( String ) entry ).trim() );
                }
            }
        }
    }

    private static void addProperty( final PhylogenyNode node, final String ref, final String value ) {
        if ( ForesterUtil.isEmpty( value ) ) {
            return;
        }
        PropertiesList pl = node.getNodeData().getProperties();
        if ( pl == null ) {
            pl = new PropertiesList();
            node.getNodeData().setProperties( pl );
        }
        final String datatype = isNumeric( value ) ? "xsd:decimal" : "xsd:string";
        pl.addProperty( new Property( ref, value, "", datatype, AppliesTo.NODE ) );
    }

    private static boolean isNumeric( final String s ) {
        if ( ForesterUtil.isEmpty( s ) ) {
            return false;
        }
        try {
            Double.parseDouble( s );
            return true;
        }
        catch ( final NumberFormatException e ) {
            return false;
        }
    }

    private static String readSource( final Object source ) throws IOException {
        final StringBuilder sb = new StringBuilder();
        try ( final BufferedReader r = ParserUtils.createReader( source, "UTF-8" ) ) {
            final char[] buf = new char[ 8192 ];
            int n;
            while ( ( n = r.read( buf ) ) != -1 ) {
                sb.append( buf, 0, n );
            }
        }
        return sb.toString();
    }

    // ---- small typed accessors over the JsonParser value model (Map / List / String / Double / Boolean / null) ----

    @SuppressWarnings( "unchecked" )
    private static Map<String, Object> asObject( final Object o ) {
        return ( o instanceof Map ) ? (Map<String, Object>) o : null;
    }

    @SuppressWarnings( "unchecked" )
    private static List<Object> asArray( final Object o ) {
        return ( o instanceof List ) ? (List<Object>) o : null;
    }

    private static String asString( final Object o ) {
        return ( o instanceof String ) ? (String) o : null;
    }

    private static Double asDouble( final Object o ) {
        return ( o instanceof Double ) ? (Double) o : null;
    }

    private static boolean isScalar( final Object o ) {
        return ( o instanceof String ) || ( o instanceof Double ) || ( o instanceof Boolean );
    }

    private static String scalarToString( final Object o ) {
        if ( o instanceof Double ) {
            return numberToString( (Double) o );
        }
        return String.valueOf( o );
    }

    /** A compact string for a JSON number: a whole value drops the trailing ".0" (a clean categorical/integer property),
     *  otherwise the plain decimal WITHOUT scientific notation (a small divergence like 0.0001 reads as "0.0001", not
     *  "1.0E-4", in the node-data popup / as a searchable value). */
    private static String numberToString( final double d ) {
        if ( ( d == Math.rint( d ) ) && !Double.isInfinite( d ) && ( Math.abs( d ) < 1e15 ) ) {
            return Long.toString( (long) d );
        }
        // stripTrailingZeros so "1.0E-4" -> 0.0001 (not "0.00010"); toPlainString never uses scientific notation
        return BigDecimal.valueOf( d ).stripTrailingZeros().toPlainString();
    }
}
