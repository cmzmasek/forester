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
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import org.forester.archaeopteryx.tools.TreeAppProperty;
import org.forester.phylogeny.Phylogeny;
import org.forester.util.ForesterUtil;

/**
 * A tree's FIGURE: what is drawn, and how, saved with the tree so reopening it gives you back the figure you
 * composed rather than the defaults.
 * <p>
 * Until this existed, only three things travelled with a tree ({@code aptx:branch_event},
 * {@code aptx:import_profile}, {@code aptx:time_axis}). Everything that actually makes a figure -- which labels
 * are drawn, the annotation columns, the clade bands, colour-by, the layout -- was lost the moment the file was
 * saved and reopened. It is also the missing half of "regenerate from a config": a recipe that can be stored can
 * be re-applied, whether by the GUI or by a renderer.
 * <p>
 * <b>Deliberately per-TREE display state only.</b> The theme, fonts and colour scheme stay global preferences, so
 * a figure sent to a colleague looks right in whatever theme they use rather than overriding their setup.
 * <p>
 * <b>Format:</b> {@code v1;key=value;key=value...}, values escaped by {@link PropertyTextCodec}. A map rather
 * than fixed fields, and UNKNOWN KEYS ARE IGNORED on load, so a figure written by a newer Archaeopteryx opens
 * (minus what the older one cannot draw) instead of failing -- the property is not a schema, it is a recipe.
 */
final class FigureSpec {

    /** phyloXML property ref under which a figure is stored, at the PHYLOGENY level. In the {@code aptx:} namespace
     *  so it stays out of the user-facing property displays. */
    static final String FIGURE_REF = "aptx:figure";
    private static final String VERSION = "v1";

    // --- keys -------------------------------------------------------------------------------------------------
    private static final String K_GRAPHICS     = "layout";        // PHYLOGENY_GRAPHICS_TYPE
    private static final String K_ORIENTATION  = "orientation";   // TREE_ORIENTATION
    private static final String K_DISPLAY_TYPE = "displaytype";   // PHYLOGENY_DISPLAY_TYPE (the phylogram tri-state)
    private static final String K_COLOR_BY     = "colorby";
    private static final String K_SIZE_BY      = "sizeby";
    private static final String K_PIE_TRAIT    = "pietrait";
    private static final String K_PIE_SIZE     = "piesize";       // the pies' diameter in px; 0 = automatic
    // the gene track (the switch itself is show.SHOW_GENES): the anchor ("auto", "none" or a family ref), the family
    // namespace ("auto" or a prefix) and what names the genes ("none", "genes", "legend") -- archaeopteryx.js's words
    private static final String K_GENE_ANCHOR  = "geneanchor";
    private static final String K_GENE_FAMILY  = "genefamily";
    private static final String K_GENE_LABELS  = "genelabels";
    private static final String K_CLADE_MODE   = "clademode";     // the columns' style (BARS / BRACKETS), else BOXES
    private static final String K_CLADE_SKIP   = "cladeskip";
    private static final String K_CLADE_LEVELS = "cladelevels";   // rank~angle~style|rank~angle~style... (the style,
                                                                  // BOXES / BARS / BRACKETS, since 0.11.200; a level
                                                                  // without one takes clademode, as every level did)
    private static final String K_CLADE_NAMES  = "cladenames";    // shaded boxes: "labels" beside each box | "legend"
    private static final String K_LABEL_PROPS  = "labelprops";    // ref|ref...
    private static final String K_COLUMNS      = "columns";       // ref:type:shape:normalized|...
    private static final String K_SHOW_PREFIX  = "show.";         // + DisplayOption.name()
    private static final String K_LABEL_DIR    = "labeldirection"; // NODE_LABEL_DIRECTION (radial layouts)
    // Show Only Matches, written only while the tree is shown through it: the switch and the searches that say which
    // tips are shown. A box is label~MODE~value~value2 (ControlPanel.searchStateForFigure); combine is
    // independent | and | or. A figure without onlymatches says nothing about the searches.
    private static final String K_ONLY_MATCHES   = "onlymatches";
    private static final String K_SEARCH_A       = "search.a";
    private static final String K_SEARCH_B       = "search.b";
    private static final String K_SEARCH_COMBINE = "search.combine";
    private static final String K_SEARCH_CASE    = "search.matchcase";
    private static final String K_SEARCH_INVERSE = "search.inverse";

    private final Map<String, String> _values = new LinkedHashMap<String, String>();

    // --- capture / apply --------------------------------------------------------------------------------------

    /** The figure the panel is currently drawing. */
    static FigureSpec capture( final TreePanel tp ) {
        final FigureSpec f = new FigureSpec();
        if ( tp == null ) {
            return f;
        }
        f.put( K_GRAPHICS, tp.getPhylogenyGraphicsType().name() );
        f.put( K_ORIENTATION, tp.getTreeOrientation().name() );
        // the phylogram / aligned-phylogram / cladogram choice is a TRI-state and already per-tab: it has its own
        // key rather than riding a boolean, which is what silently turned "aligned" into "cladogram" once before
        final Options.PHYLOGENY_DISPLAY_TYPE dt = tp.getTreeDisplayTypeForThisTab();
        if ( dt != null ) {
            f.put( K_DISPLAY_TYPE, dt.name() );
        }
        for( final DisplayOption opt : DisplayOption.values() ) {
            if ( opt != DisplayOption.DISPLAY_AS_PHYLOGRAM ) { // carried by K_DISPLAY_TYPE, above
                f.put( K_SHOW_PREFIX + opt.name(), Boolean.toString( tp.shows( opt ) ) );
            }
        }
        // the radial layouts' label direction: the default became RADIAL on 2026-09-27, and a figure made before
        // that with flat labels must be able to say so -- a spec that cannot pin it renders differently across
        // versions, which is the one thing a scripted figure exists to prevent
        // ...and only for a RADIAL figure: the direction is a frame-wide option, so a rectangular figure carrying
        // it would reset the user's preference on being opened, for a setting it never draws
        if ( tp.isRadialLayout() ) {
            f.put( K_LABEL_DIR, tp.getOptions().getNodeLabelDirection().name() );
        }
        f.put( K_COLOR_BY, tp.getColorByPropertyRef() );
        f.put( K_SIZE_BY, tp.getSizeByPropertyRef() );
        f.put( K_PIE_TRAIT, tp.getAncestralPieTrait() );
        f.put( K_PIE_SIZE, Integer.toString( tp.getAncestralPieSize() ) );
        if ( tp.treeHasGenomeRegions() ) { // a tree with no genes says nothing about them
            f.put( K_GENE_ANCHOR, tp.getGeneAnchor() );
            f.put( K_GENE_FAMILY, ( tp.getGeneFamilyNamespaceSetting() == null ) ? GeneTrack.ANCHOR_AUTO
                    : tp.getGeneFamilyNamespaceSetting() );
            f.put( K_GENE_LABELS, tp.getGeneLabelMode().name().toLowerCase( java.util.Locale.ROOT ) );
        }
        f.put( K_CLADE_MODE, ( tp.getCladeBandsMode() == null ) ? null : tp.getCladeBandsMode().name() );
        f.put( K_CLADE_SKIP, Boolean.toString( tp.isCladeBandsSkipSingletons() ) );
        f.put( K_CLADE_LEVELS, joinCladeLevels( tp.getCladeLevelSpecs() ) );
        f.put( K_CLADE_NAMES, tp.isCladeBoxLabels() ? "labels" : "legend" );
        f.put( K_LABEL_PROPS, joinList( tp.getLabelPropertyRefs() ) );
        f.put( K_COLUMNS, joinColumns( tp.getAnnotationColumnSpecs() ) );
        final String[] ask = tp.tipFilterAsk(); // { A, B, combine, match case, inverse }; null: every tip is shown
        if ( ask != null ) {
            f.put( K_ONLY_MATCHES, "true" );
            if ( !ForesterUtil.isEmpty( ask[ 0 ] ) ) {
                f.put( K_SEARCH_A, ask[ 0 ] );
            }
            if ( !ForesterUtil.isEmpty( ask[ 1 ] ) ) {
                f.put( K_SEARCH_B, ask[ 1 ] );
            }
            f.put( K_SEARCH_COMBINE, ask[ 2 ] );
            f.put( K_SEARCH_CASE, ask[ 3 ] );
            f.put( K_SEARCH_INVERSE, ask[ 4 ] );
        }
        return f;
    }

    /**
     * Applies this figure to the panel. Anything the spec does not mention is left alone, and a value that no
     * longer makes sense (a rank the tree no longer has, an enum from a newer version) is skipped rather than
     * thrown -- a figure is a request, not a contract.
     */
    void applyTo( final TreePanel tp ) {
        if ( tp == null ) {
            return;
        }
        final Options.PHYLOGENY_GRAPHICS_TYPE g = enumOf( Options.PHYLOGENY_GRAPHICS_TYPE.class, get( K_GRAPHICS ) );
        if ( g != null ) {
            tp.setPhylogenyGraphicsType( g );
        }
        final Options.TREE_ORIENTATION o = enumOf( Options.TREE_ORIENTATION.class, get( K_ORIENTATION ) );
        if ( o != null ) {
            tp.setTreeOrientation( o );
        }
        final Options.PHYLOGENY_DISPLAY_TYPE dt = enumOf( Options.PHYLOGENY_DISPLAY_TYPE.class,
                                                          get( K_DISPLAY_TYPE ) );
        if ( ( dt != null ) && ( tp.getControlPanel() != null ) ) {
            tp.getControlPanel().setTreeDisplayType( dt );
        }
        final Options.NODE_LABEL_DIRECTION ld = enumOf( Options.NODE_LABEL_DIRECTION.class, get( K_LABEL_DIR ) );
        if ( ld != null ) {
            final MainFrame frame = ( tp.getMainPanel() == null ) ? null : tp.getMainPanel().getMainFrame();
            if ( frame != null ) {
                // the option AND its menu checkbox: updateOptions rewrites the option from the checkbox on every
                // menu action, so a direction set behind the checkbox's back lasted until the next click
                frame.setNodeLabelDirection( ld );
            }
            else {
                tp.getOptions().setNodeLabelDirection( ld ); // aptx_render: no frame, no menus
            }
        }
        // by shows(): what this sets and what the load-time guesses leave alone are one test (DISPLAY_AS_PHYLOGRAM
        // is never a per-tab boolean: displaytype carries it, above)
        for( final DisplayOption opt : DisplayOption.values() ) {
            final Boolean on = shows( opt );
            if ( on != null ) {
                tp.setShows( opt, on.booleanValue() );
            }
        }
        final String color_by = get( K_COLOR_BY );
        tp.setColorByPropertyRef( emptyToNull( color_by ) );
        // Color by OFF said in so many words (every figure saved with it off says colorby=""): the load-time auto-colour
        // runs after this, and a figure must not reopen coloured (before 0.11.198 it did)
        tp.setColorByOffByFigure( ( color_by != null ) && ( emptyToNull( color_by ) == null ) );
        tp.setSizeByPropertyRef( emptyToNull( get( K_SIZE_BY ) ) );
        tp.setAncestralPieTrait( emptyToNull( get( K_PIE_TRAIT ) ) );
        final String pie_size = emptyToNull( get( K_PIE_SIZE ) );
        if ( pie_size != null ) {
            try {
                tp.setAncestralPieSize( Integer.parseInt( pie_size.trim() ) ); // absent or not a number: left alone
            }
            catch ( final NumberFormatException e ) {
                // a figure is a request, not a contract
            }
        }
        // the gene track: the namespace FIRST (setting it sends the anchor back to automatic), then the anchor
        if ( emptyToNull( get( K_GENE_FAMILY ) ) != null ) {
            tp.setGeneFamilyNamespace( get( K_GENE_FAMILY ).trim() );
        }
        if ( emptyToNull( get( K_GENE_ANCHOR ) ) != null ) {
            tp.setGeneAnchor( get( K_GENE_ANCHOR ).trim() );
        }
        if ( GeneTrack.LabelMode.of( get( K_GENE_LABELS ) ) != null ) { // a word we do not know: left alone
            tp.setGeneLabelMode( GeneTrack.LabelMode.of( get( K_GENE_LABELS ) ) );
        }
        final List<String> labels = splitList( get( K_LABEL_PROPS ) );
        tp.setLabelPropertyRefs( ( get( K_LABEL_PROPS ) == null ) ? null : labels );
        tp.setAnnotationColumns( parseColumns( get( K_COLUMNS ) ) );
        // a saved figure restores an EXPLICIT column order: the tab must not re-sort it, whatever mode produced it
        if ( MatrixColumnOrder.matrixRefs( tp.getAnnotationColumnSpecs() ).size() > 1 ) {
            tp.setMatrixColumnOrder( MatrixColumnOrder.Mode.MANUAL );
        }
        final List<CladeLevel.Spec> levels = parseCladeLevels( get( K_CLADE_LEVELS ) );
        final TreePanel.CLADE_VIS mode = enumOf( TreePanel.CLADE_VIS.class, get( K_CLADE_MODE ) );
        if ( !levels.isEmpty() && ( mode != null ) ) {
            tp.setCladeBoxLabels( "labels".equals( get( K_CLADE_NAMES ) ) ); // before the levels: they build the legend
            tp.setCladeLevels( levels, mode, Boolean.parseBoolean( get( K_CLADE_SKIP ) ) );
        }
        else {
            tp.clearCladeBands();
        }
        // Show Only Matches: the searches go into the window's search boxes (this tab is the one in front) and the
        // tree is narrowed by them, as when the figure was saved. A figure that does not say so leaves them alone.
        if ( Boolean.parseBoolean( get( K_ONLY_MATCHES ) ) && ( tp.getControlPanel() != null )
                && ( tp.getMainPanel() != null ) && ( tp.getMainPanel().getCurrentTreePanel() == tp ) ) {
            tp.getControlPanel().applyFigureSearch( get( K_SEARCH_A ), get( K_SEARCH_B ), get( K_SEARCH_COMBINE ),
                                                    Boolean.parseBoolean( get( K_SEARCH_CASE ) ),
                                                    Boolean.parseBoolean( get( K_SEARCH_INVERSE ) ) );
        }
    }

    // --- what the figure names: the load-time guesses leave these alone ---------------------------------------

    /**
     * Whether this figure sets {@code opt} -- the test {@link #applyTo} itself uses (through {@link #shows}), so "the
     * figure set it" and "a load-time guess leaves it alone" are one question: a {@code show.} key with any value
     * (an empty one reads as off); for {@link DisplayOption#DISPLAY_AS_PHYLOGRAM}, a {@code displaytype} this
     * version knows (an unknown one is skipped, so the guess decides).
     */
    boolean names( final DisplayOption opt ) {
        if ( opt == DisplayOption.DISPLAY_AS_PHYLOGRAM ) {
            return enumOf( Options.PHYLOGENY_DISPLAY_TYPE.class, get( K_DISPLAY_TYPE ) ) != null;
        }
        return get( K_SHOW_PREFIX + opt.name() ) != null;
    }

    /** The on/off {@link #applyTo} sets for {@code opt}, or null when this figure does not name it (and for
     *  {@link DisplayOption#DISPLAY_AS_PHYLOGRAM}, a three-way choice: ask {@link #names}). */
    Boolean shows( final DisplayOption opt ) {
        if ( ( opt == DisplayOption.DISPLAY_AS_PHYLOGRAM ) || !names( opt ) ) {
            return null;
        }
        return Boolean.valueOf( Boolean.parseBoolean( get( K_SHOW_PREFIX + opt.name() ) ) );
    }

    /** Whether this figure sets the radial layouts' label direction (a value this version knows, as applyTo). */
    boolean namesLabelDirection() {
        return enumOf( Options.NODE_LABEL_DIRECTION.class, get( K_LABEL_DIR ) ) != null;
    }

    /** The figure a tree gets when everything is switched off -- what "Clear All Overlays" applies. Only the
     *  overlays: the layout and which labels are drawn are left as they are, because clearing overlays should not
     *  also re-orient the tree or strip its labels. */
    static FigureSpec overlaysOff() {
        final FigureSpec f = new FigureSpec();
        f.put( K_COLOR_BY, "" );
        f.put( K_SIZE_BY, "" );
        f.put( K_PIE_TRAIT, "" );
        f.put( K_CLADE_LEVELS, "" );
        f.put( K_LABEL_PROPS, "" );
        f.put( K_COLUMNS, "" );
        return f;
    }

    boolean isEmpty() {
        return _values.isEmpty();
    }

    /** The layout this figure sets, or null when it names none this version knows (as {@link #applyTo}). */
    Options.PHYLOGENY_GRAPHICS_TYPE layout() {
        return enumOf( Options.PHYLOGENY_GRAPHICS_TYPE.class, get( K_GRAPHICS ) );
    }

    /**
     * What this figure sets, in a few words -- for aptx_render's report, e.g. "layout unrooted, Color by vipr:Host,
     * 1 clade level". Read as {@link #applyTo} reads it: a value this version does not know is left out.
     */
    String summary() {
        final List<String> parts = new ArrayList<String>();
        final Options.PHYLOGENY_GRAPHICS_TYPE g = layout();
        if ( g != null ) {
            parts.add( "layout " + words( g.name() ) );
        }
        final Options.TREE_ORIENTATION o = enumOf( Options.TREE_ORIENTATION.class, get( K_ORIENTATION ) );
        if ( o != null ) {
            parts.add( "orientation " + words( o.name() ) );
        }
        final Options.PHYLOGENY_DISPLAY_TYPE dt = enumOf( Options.PHYLOGENY_DISPLAY_TYPE.class, get( K_DISPLAY_TYPE ) );
        if ( dt != null ) {
            parts.add( words( dt.name() ) );
        }
        final Options.NODE_LABEL_DIRECTION ld = enumOf( Options.NODE_LABEL_DIRECTION.class, get( K_LABEL_DIR ) );
        if ( ld != null ) {
            parts.add( words( ld.name() ) + " labels" );
        }
        final String color_by = get( K_COLOR_BY );
        if ( color_by != null ) {
            parts.add( "Color by " + ( ( emptyToNull( color_by ) == null ) ? "off" : color_by ) );
        }
        if ( emptyToNull( get( K_SIZE_BY ) ) != null ) {
            parts.add( "Size by " + get( K_SIZE_BY ) );
        }
        if ( emptyToNull( get( K_PIE_TRAIT ) ) != null ) {
            parts.add( "pies of " + get( K_PIE_TRAIT ) );
        }
        final int levels = parseCladeLevels( get( K_CLADE_LEVELS ) ).size();
        if ( ( levels > 0 ) && ( enumOf( TreePanel.CLADE_VIS.class, get( K_CLADE_MODE ) ) != null ) ) {
            parts.add( levels + ( ( levels == 1 ) ? " clade level" : " clade levels" ) );
        }
        final int columns = parseColumns( get( K_COLUMNS ) ).size();
        if ( columns > 0 ) {
            parts.add( columns + ( ( columns == 1 ) ? " annotation column" : " annotation columns" ) );
        }
        if ( get( K_LABEL_PROPS ) != null ) {
            parts.add( "label fields" );
        }
        int switches = 0;
        for( final DisplayOption opt : DisplayOption.values() ) {
            if ( shows( opt ) != null ) {
                ++switches;
            }
        }
        if ( switches > 0 ) {
            parts.add( switches + ( ( switches == 1 ) ? " display switch" : " display switches" ) );
        }
        return String.join( ", ", parts );
    }

    private static String words( final String enum_name ) {
        return enum_name.toLowerCase( java.util.Locale.ROOT ).replace( '_', ' ' );
    }

    // --- serialization ----------------------------------------------------------------------------------------

    String toPropertyValue() {
        final StringBuilder sb = new StringBuilder( VERSION );
        for( final Map.Entry<String, String> e : _values.entrySet() ) {
            sb.append( ';' ).append( e.getKey() ).append( '=' ).append( PropertyTextCodec.esc( e.getValue() ) );
        }
        return sb.toString();
    }

    /** Never throws: a corrupt or unrecognised value yields null (no figure) rather than a failed tree load. */
    static FigureSpec parse( final String s ) {
        if ( ForesterUtil.isEmpty( s ) ) {
            return null;
        }
        final String[] fields = s.split( ";", -1 );
        if ( ( fields.length < 1 ) || !VERSION.equals( fields[ 0 ] ) ) {
            return null; // an unknown version: better no figure than a misread one
        }
        final FigureSpec f = new FigureSpec();
        for( int i = 1; i < fields.length; ++i ) {
            final int eq = fields[ i ].indexOf( '=' );
            if ( eq > 0 ) {
                f._values.put( fields[ i ].substring( 0, eq ),
                               PropertyTextCodec.unesc( fields[ i ].substring( eq + 1 ) ) );
            }
        }
        return f.isEmpty() ? null : f;
    }

    // --- helpers ----------------------------------------------------------------------------------------------

    private void put( final String k, final String v ) {
        _values.put( k, ( v == null ) ? "" : v );
    }

    String get( final String k ) {
        return _values.get( k );
    }

    private static String emptyToNull( final String s ) {
        return ForesterUtil.isEmpty( s ) ? null : s;
    }

    private static <E extends Enum<E>> E enumOf( final Class<E> type, final String name ) {
        if ( ForesterUtil.isEmpty( name ) ) {
            return null;
        }
        try {
            return Enum.valueOf( type, name );
        }
        catch ( final IllegalArgumentException e ) {
            return null; // a value this version does not know -- skip it rather than fail the load
        }
    }

    private static String joinList( final List<String> items ) {
        if ( items == null ) {
            return null;
        }
        final StringBuilder sb = new StringBuilder();
        for( final String s : items ) {
            if ( sb.length() > 0 ) {
                sb.append( '|' );
            }
            sb.append( s );
        }
        return sb.toString();
    }

    private static List<String> splitList( final String s ) {
        final List<String> out = new ArrayList<String>();
        if ( ForesterUtil.isEmpty( s ) ) {
            return out;
        }
        for( final String p : s.split( "\\|", -1 ) ) {
            if ( !ForesterUtil.isEmpty( p ) ) {
                out.add( p );
            }
        }
        return out;
    }

    private static String joinColumns( final List<AnnotationColumns.ColumnSpec> specs ) {
        if ( specs == null ) {
            return null;
        }
        final StringBuilder sb = new StringBuilder();
        for( final AnnotationColumns.ColumnSpec c : specs ) {
            if ( sb.length() > 0 ) {
                sb.append( '|' );
            }
            sb.append( c._ref ).append( '~' ).append( c._type.name() ).append( '~' ).append( c._shape.name() )
                    .append( '~' ).append( c._normalized );
        }
        return sb.toString();
    }

    private static List<AnnotationColumns.ColumnSpec> parseColumns( final String s ) {
        final List<AnnotationColumns.ColumnSpec> out = new ArrayList<AnnotationColumns.ColumnSpec>();
        for( final String item : splitList( s ) ) {
            final String[] p = item.split( "~", -1 );
            if ( p.length < 2 ) {
                continue;
            }
            final AnnotationColumns.Type t = enumOf( AnnotationColumns.Type.class, p[ 1 ] );
            if ( t == null ) {
                continue;
            }
            final AnnotationColumns.SymbolShape shape = ( p.length > 2 )
                    ? enumOf( AnnotationColumns.SymbolShape.class, p[ 2 ] ) : null;
            final boolean norm = ( p.length > 3 ) && Boolean.parseBoolean( p[ 3 ] );
            out.add( new AnnotationColumns.ColumnSpec( p[ 0 ], t,
                    ( shape == null ) ? AnnotationColumns.SymbolShape.CIRCLE : shape, norm ) );
        }
        return out;
    }

    private static String joinCladeLevels( final List<CladeLevel.Spec> specs ) {
        if ( specs == null ) {
            return null;
        }
        final StringBuilder sb = new StringBuilder();
        for( final CladeLevel.Spec c : specs ) {
            if ( sb.length() > 0 ) {
                sb.append( '|' );
            }
            sb.append( c.getRank() ).append( '~' ).append( c.getLabelAngle().name() );
            if ( c.getStyle() != null ) { // a tab's specs are resolved; a reader before 0.11.200 ignores the third part
                sb.append( '~' ).append( c.getStyle().name() );
            }
        }
        return sb.toString();
    }

    private static List<CladeLevel.Spec> parseCladeLevels( final String s ) {
        final List<CladeLevel.Spec> out = new ArrayList<CladeLevel.Spec>();
        for( final String item : splitList( s ) ) {
            final String[] p = item.split( "~", -1 );
            if ( ForesterUtil.isEmpty( p[ 0 ] ) ) {
                continue;
            }
            final TreePanel.CLADE_LABEL_ANGLE a = ( p.length > 1 )
                    ? enumOf( TreePanel.CLADE_LABEL_ANGLE.class, p[ 1 ] ) : null;
            // the level's own style; absent (a figure before 0.11.200) or unknown = the figure's clademode
            final TreePanel.CLADE_VIS style = ( p.length > 2 ) ? enumOf( TreePanel.CLADE_VIS.class, p[ 2 ] ) : null;
            out.add( new CladeLevel.Spec( p[ 0 ], a, style ) );
        }
        return out;
    }

    // --- storage on the tree ----------------------------------------------------------------------------------

    /**
     * Reads the figure stored on {@code phy}, or null: ONLY a {@code <property applies_to="phylogeny">} that is a
     * direct child of {@code <phylogeny>}. A figure on a clade -- where 0.11.117 to 0.11.172 put it, on the root --
     * is IGNORED (Christian, 2026-09-30: a hard break), so this deliberately does not use
     * {@link TreeAppProperty#read}, which falls back to the nodes.
     */
    static FigureSpec readFrom( final Phylogeny phy ) {
        if ( ( phy == null ) || ( phy.getProperties() == null ) ) {
            return null;
        }
        for( final org.forester.phylogeny.data.Property p : phy.getProperties().getProperties() ) {
            if ( FIGURE_REF.equals( p.getRef() ) ) {
                return parse( p.getValue() );
            }
        }
        return null;
    }

    /**
     * Stores {@code spec} on {@code phy} at the phylogeny level, replacing any figure already there (or removing it
     * when {@code spec} is null or empty). {@link TreeAppProperty#write} also deletes any figure on a clade, the
     * dead copy a file from 0.11.117 to 0.11.172 carries on its root, so a re-saved file holds no figure that is never
     * read. Called just before the tree is written, so a saved file carries the figure that was on screen.
     */
    static void writeToTree( final Phylogeny phy, final FigureSpec spec ) {
        TreeAppProperty.write( phy, FIGURE_REF, ( ( spec == null ) || spec.isEmpty() ) ? null : spec.toPropertyValue() );
    }

    private FigureSpec() {
    }
}
