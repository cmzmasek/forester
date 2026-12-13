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

import java.io.File;
import java.io.IOException;
import java.util.Locale;

import org.forester.archaeopteryx.AptxUtil.GraphicsExportType;
import org.forester.io.parsers.PhylogenyParser;
import org.forester.io.parsers.util.ParserUtils;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.factories.ParserBasedPhylogenyFactory;

/**
 * Renders a phylogeny to a figure file without a user ever seeing a window -- the engine behind the
 * {@code aptx_render} command-line tool.
 * <p>
 * <b>This is the public facade over a package-private world.</b> The exporters, {@link ExportSizeSpec} and the
 * display toggles all live inside this package, so a tool in {@code org.forester.application} cannot reach them;
 * everything GUI-coupled stays here, behind one entry point.
 * <p>
 * <b>It needs a display, and that is not a detail.</b> Archaeopteryx's display state IS its Swing control panel --
 * {@link TreePanel} reads it in over a hundred places -- so rendering means building the real panel. A window is
 * created but never shown. On a desktop that just works; on a headless server it needs {@code xvfb-run}. Making
 * this genuinely headless means decoupling display state from Swing, which is a refactor, not a flag.
 * <p>
 * <b>Reproducibility is the whole point, so the render must not inherit the operator's GUI preferences.</b> A tool
 * that silently picked up whatever the last person left set in Archaeopteryx would produce a different figure on
 * every machine -- which would defeat the feature. {@link #isolateSettings()} points the settings directory at a
 * throwaway location BEFORE any Archaeopteryx class loads, so the render starts from documented defaults and the
 * user's own saved settings are neither read nor written.
 */
public final class FigureRenderer {

    public enum Style {
        RECTANGULAR, CIRCULAR, UNROOTED
    }

    /** The value of {@link Spec#color_by_ref} (aptx_render's {@code -color=none}) that asks for no colouring. */
    public static final String COLOR_NONE = "none";

    /** The default figure size: an ordinary journal figure (see {@link Spec#size}), and the page below which a pixel
     *  size gets a note ({@link #smallPixelPageNote}). */
    public static final String DEFAULT_SIZE = "180x130mm";

    /** What the figure should look like. Null means "leave at the default". */
    public static final class Spec {

        /** null = the layout of the figure saved with the tree, else rectangular. A style given wins over it. */
        public Style   style           = null;
        /**
         * Whether the figure saved with the tree (its {@code aptx:figure}) is applied, as the window applies it on
         * opening: Color by, clade marks, annotation columns, label fields, display switches, the layout. Each flag
         * given wins over it. false renders from the documented defaults and the flags only (aptx_render
         * -nofigure), for a script whose figure must not change when the file is saved again from the window.
         */
        public boolean use_figure      = true;
        /** null = decide from the tree (a phylogram when it has branch lengths). */
        public Boolean phylogram       = null;
        public boolean support         = false;
        public boolean branch_lengths  = false;
        /** A metadata field's reference, {@link #COLOR_NONE} for no colouring at all, or null: as the saved figure
         *  says, else as the window colours the tree on opening it. */
        public String  color_by_ref    = null;
        /** How tip labels sit in the circular and unrooted layouts; null = the program's default (RADIAL, along the
         *  spoke, since the default changed on 2026-09-27 -- a scripted figure that wants the flat labels of before
         *  says so here, or it renders differently across versions, which is the one thing it exists to prevent). */
        public Options.NODE_LABEL_DIRECTION label_direction = null;
        /**
         * e.g. "170x120mm", "8x6in", "1200x900px"; null = size from {@link #width}/{@link #height}.
         * <p>
         * The default is a PHYSICAL size, not a pixel count, and deliberately so: the tree is laid out in
         * point-space, so a 12 pt font on a physically small page swamps it -- a pixel default like 1200x900 at
         * 300 dpi is only 4 x 3 inches, and figures came out cramped, with radial labels truncated to a few
         * characters. 180 x 130 mm is an ordinary journal figure and looks right with no flags at all.
         */
        public String  size            = DEFAULT_SIZE;
        public int     dpi             = 300;
        public int     width           = 1200;
        public int     height          = 900;
    }

    private FigureRenderer() {
    }

    /** The version aptx_render reports: Archaeopteryx's own -- it ships in the program's jar and draws with its
     *  code (through 0.11.212 its banner said a frozen "1.0.0 (2026-08-30)" of its own). */
    public static String version() {
        return AptxConstants.VERSION;
    }

    /** The date of {@link #version()}. */
    public static String date() {
        return AptxConstants.PRG_DATE;
    }

    /**
     * Points the Archaeopteryx settings directory at a throwaway location. MUST be called before any
     * Archaeopteryx class is loaded -- i.e. the first statement of a tool's {@code main} -- or the saved
     * preferences will already have been read. See the class comment for why this matters.
     */
    public static void isolateSettings() {
        if ( System.getProperty( "archaeopteryx.cache.dir" ) == null ) {
            final File dir = new File( System.getProperty( "java.io.tmpdir" ),
                                       "aptx-render-" + System.nanoTime() );
            dir.mkdirs();
            System.setProperty( "archaeopteryx.cache.dir", dir.getAbsolutePath() );
            // NOT deleteOnExit(): that removes a directory only when it is EMPTY, and settings files get written
            // into this one as the JVM shuts down -- so a batch job would strew a directory per figure across the
            // temp folder. Delete the contents ourselves, then the directory.
            Runtime.getRuntime().addShutdownHook( new Thread( () -> {
                final File[] files = dir.listFiles();
                if ( files != null ) {
                    for ( final File f : files ) {
                        f.delete();
                    }
                }
                dir.delete();
            } ) );
        }
    }

    /** The export format for an output file, from its extension; null when the extension is not one we write. */
    public static GraphicsExportType formatFor( final File output ) {
        final String n = output.getName().toLowerCase( Locale.ROOT );
        final int dot = n.lastIndexOf( '.' );
        if ( dot < 0 ) {
            return null;
        }
        switch ( n.substring( dot + 1 ) ) {
            case "pdf":
                return GraphicsExportType.PDF;
            case "svg":
                return GraphicsExportType.SVG;
            case "eps":
                return GraphicsExportType.EPS;
            case "png":
                return GraphicsExportType.PNG;
            case "jpg":
            case "jpeg":
                return GraphicsExportType.JPG;
            case "tif":
            case "tiff":
                return GraphicsExportType.TIFF;
            default:
                return null;
        }
    }

    /**
     * Parses a size such as {@code 170x120mm}, {@code 8x6in} or {@code 1200x900px}.
     *
     * @return null if it does not parse, so the caller can report the user's own string back to them
     */
    static ExportSizeSpec parseSize( final String s, final int dpi ) {
        if ( ForesterUtilShim.isEmpty( s ) ) {
            return null;
        }
        final String t = s.trim().toLowerCase( Locale.ROOT );
        ExportSizeSpec.Unit unit;
        final String num;
        if ( t.endsWith( "mm" ) ) {
            unit = ExportSizeSpec.Unit.MILLIMETERS;
            num = t.substring( 0, t.length() - 2 );
        }
        else if ( t.endsWith( "in" ) ) {
            unit = ExportSizeSpec.Unit.INCHES;
            num = t.substring( 0, t.length() - 2 );
        }
        else if ( t.endsWith( "px" ) ) {
            unit = ExportSizeSpec.Unit.PIXELS;
            num = t.substring( 0, t.length() - 2 );
        }
        else {
            return null;
        }
        final int x = num.indexOf( 'x' );
        if ( x < 1 ) {
            return null;
        }
        try {
            final double w = Double.parseDouble( num.substring( 0, x ).trim() );
            final double h = Double.parseDouble( num.substring( x + 1 ).trim() );
            if ( !( w > 0 ) || !( h > 0 ) ) {
                return null;
            }
            return new ExportSizeSpec( unit, w, h, dpi );
        }
        catch ( final NumberFormatException e ) {
            return null;
        }
    }

    /**
     * A note for a PIXEL size whose page is smaller than the default figure ({@link #DEFAULT_SIZE}) in either
     * direction at a dpi above 72; null otherwise. The tree is laid out in points, so text keeps its size and a pixel
     * count at a high dpi is a small page with little room for the tree: 900x900px at 300 dpi is a 76 mm square
     * (measured: the clustergram demo lost its whole dendrogram there, and drew cleanly at -dpi=72). What a pixel size
     * MEANS is not changed, only said: it has meant this page since it existed, and changing it would change every
     * scripted figure. No note for a size in mm or inches (that page is what was asked for), nor at 72 dpi or below
     * (the page is then at least as large as the pixel count, laid out like a window of that size).
     */
    public static String smallPixelPageNote( final String size, final int dpi ) {
        final ExportSizeSpec s = parseSize( size, dpi );
        if ( ( s == null ) || ( s.unit() != ExportSizeSpec.Unit.PIXELS ) || ( s.dpi() <= 72 ) ) {
            return null;
        }
        final ExportSizeSpec d = parseSize( DEFAULT_SIZE, dpi );
        if ( ( s.layoutWidthPt() >= d.layoutWidthPt() ) && ( s.layoutHeightPt() >= d.layoutHeightPt() ) ) {
            return null;
        }
        return String.format( Locale.ROOT,
                              "%d × %d px at %d dpi is a %.1f × %.1f mm page, smaller than the default %.0f × %.0f mm"
                                      + " figure: text keeps its size in points, so the tree gets less room. For the"
                                      + " layout of a window this size use -dpi=72; for a printed figure give the size"
                                      + " in mm.",
                              s.imageWidthPx(), s.imageHeightPx(), s.dpi(),
                              s.widthInches() * ExportSizeSpec.MM_PER_INCH, s.heightInches() * ExportSizeSpec.MM_PER_INCH,
                              d.widthInches() * ExportSizeSpec.MM_PER_INCH, d.heightInches() * ExportSizeSpec.MM_PER_INCH );
    }

    /**
     * Reads a tree file the way the WINDOW reads it -- the same parser options (incl. bracket annotations: a BEAST
     * tree's posterior, node ages and traits) and the same internal-label promotion, each through the one shared
     * helper -- or "the same command gives the same figure" is false. May return an empty array; never null.
     */
    public static Phylogeny[] readTrees( final File input ) throws IOException {
        final PhylogenyParser parser = ParserUtils.createParserDependingOnFileType( input, true );
        AptxUtil.applyParserOptions( parser );
        final Phylogeny[] phys = ParserBasedPhylogenyFactory.getInstance().create( input, parser );
        AptxUtil.applyInternalLabelPolicy( phys, parser );
        HeightDateConverter.convertHeightsToDates( phys );
        BranchLengthDateConverter.dateTreesFromBranchLengths( phys );
        return ( phys == null ) ? new Phylogeny[ 0 ] : phys;
    }

    /**
     * Renders {@code phy} into {@code output}. Returns the export report (the same wording the GUI shows).
     *
     * @throws IOException on a write failure, an unknown output extension, or an unparseable size
     */
    public static String render( final Phylogeny phy, final File output, final Spec spec ) throws IOException {
        if ( ( phy == null ) || phy.isEmpty() ) {
            throw new IOException( "tree is empty" );
        }
        final Phylogeny tree;
        if ( !spec.use_figure && ( FigureSpec.readFrom( phy ) != null ) ) {
            tree = phy.copy(); // without its figure; the caller's tree keeps it
            FigureSpec.writeToTree( tree, null );
        }
        else {
            tree = phy;
        }
        final GraphicsExportType type = formatFor( output );
        if ( type == null ) {
            throw new IOException( "cannot tell the format from the file name \"" + output.getName()
                    + "\" (use .pdf, .svg, .eps, .png, .jpg or .tiff)" );
        }
        // ALWAYS go through an ExportSizeSpec, even when no size was asked for (then: the pixel size at the
        // requested DPI). One path instead of two, and it buys two things the second path did not have: the
        // radial layouts get FITTED to the output canvas (layoutForExportSize), and -dpi actually does something
        // -- the unsized raster export used to size from the GUI's raster-export SCALE and ignore DPI entirely.
        final ExportSizeSpec size;
        if ( !ForesterUtilShim.isEmpty( spec.size ) ) {
            size = parseSize( spec.size, spec.dpi );
            if ( size == null ) {
                throw new IOException( "cannot read the size \"" + spec.size
                        + "\" (expected something like 170x120mm, 8x6in or 1200x900px)" );
            }
        }
        else {
            size = new ExportSizeSpec( ExportSizeSpec.Unit.PIXELS, spec.width, spec.height, spec.dpi );
        }
        // ON THE EDT. The frame is showing (it has to be -- see below), so the event thread is painting it; doing
        // the layout and the export from another thread lets a repaint re-run calcParametersForPainting in
        // between and quietly change the figure, which would defeat the determinism this class exists for.
        final String report;
        if ( javax.swing.SwingUtilities.isEventDispatchThread() ) {
            report = renderOnEdt( tree, output, type, size, spec );
        }
        else {
            final String[] out = new String[ 1 ];
            final IOException[] err = new IOException[ 1 ];
            try {
                javax.swing.SwingUtilities.invokeAndWait( () -> {
                    try {
                        out[ 0 ] = renderOnEdt( tree, output, type, size, spec );
                    }
                    catch ( final IOException e ) {
                        err[ 0 ] = e;
                    }
                } );
            }
            catch ( final Exception e ) {
                throw new IOException( e.getMessage(), e );
            }
            if ( err[ 0 ] != null ) {
                throw err[ 0 ];
            }
            report = out[ 0 ];
        }
        // ONE exit for both threads: the report plus, for a pixel size that makes a small page, what that page is
        final String note = smallPixelPageNote( spec.size, spec.dpi );
        return ( note == null ) ? report : ( report + "\nNote: " + note );
    }

    /**
     * What the figure saved with {@code phy} sets, for aptx_render's report: null when it carries none (or one with
     * nothing this version applies).
     */
    public static String figureSummary( final Phylogeny phy ) {
        final FigureSpec f = FigureSpec.readFrom( phy );
        if ( ( f == null ) || f.isEmpty() ) {
            return null;
        }
        final String what = f.summary();
        return what.isEmpty() ? null : what;
    }

    /** Test hook: called with the panel just before it is exported (the frame is disposed after). */
    private static java.util.function.Consumer<TreePanel> _before_export_for_test = null;

    static void inspectBeforeExportForTest( final java.util.function.Consumer<TreePanel> c ) {
        _before_export_for_test = c;
    }

    private static String renderOnEdt( final Phylogeny phy,
                                       final File output,
                                       final GraphicsExportType type,
                                       final ExportSizeSpec size,
                                       final Spec spec )
            throws IOException {
        final boolean previously_rendering_only = MainFrame.isRenderingOnly();
        MainFrame mf = null;
        try {
            MainFrame.setRenderingOnly( true ); // no load-time dialogs: a modal would hang a pipeline forever
            mf = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration() );
            // The layout measures label widths through the panel's own Graphics
            // (TreePanel.calculateLongestExtNodeInfo), and Swing hands one out only for a SHOWING component --
            // being merely displayable (pack()) is not enough. So realize it far off-screen: the measurement is
            // exactly the GUI's, and nothing appears in front of anyone. Under xvfb there is no screen anyway.
            mf._window.setLocation( -32000, -32000 );
            mf._window.setVisible( true );
            final MainPanel mp = mf.getMainPanel();
            final TreePanel tp = mp.getCurrentTreePanel();
            applyStyle( tp, mp.getControlPanel(), spec );
            // nobody can drag a legend off the tree in a rendered figure: it gets a column of its own
            tp.setReserveLegendColumn( true );
            // Re-fit after the style change. Switching TO a radial type invalidates the radial diameter, and the
            // GUI re-fits at that point (MainFrame.typeChanged) precisely because otherwise the first radial
            // layout uses a stale rectangular preferred size and the circle comes out off-centre.
            mp.getControlPanel().showWhole();
            final int w = size.layoutWidthPt();
            final int h = size.layoutHeightPt();
            // Size the panel so the radial paths centre on the output canvas -- but do NOT lay out here. The
            // exporters call layoutForExportSize() themselves, and laying out first at the hidden frame's size
            // CACHES label widths (calculateLongestExtNodeInfo) computed for a much smaller radial diameter:
            // circular figures then came out with a small ring and labels truncated to a few characters even
            // though the page had room for them.
            tp.setSize( w, h );
            if ( _before_export_for_test != null ) {
                _before_export_for_test.accept( tp );
            }
            // PDF has its OWN exporter -- neither AptxUtil entry point handles it (the GUI routes it separately
            // too), and passing PDF to the raster path silently writes nothing at all.
            if ( type == GraphicsExportType.PDF ) {
                final int[] token = tp.layoutForExportSize( w, h );
                try {
                    return PdfExporter.writePhylogenyToPdfExactSize( output.getAbsolutePath(), tp, w, h,
                                                                     tp.getOptions()
                                                                             .isGraphicsExportWhiteBackground() );
                }
                finally {
                    tp.restoreLayoutAfterExport( token );
                }
            }
            return AptxUtil.writePhylogenyToGraphicsFileAtSize( output.getAbsolutePath(), tp, type,
                                                                tp.getOptions(), size );
        }
        finally {
            if ( mf != null ) {
                mf.dispose();
            }
            // RESTORE, do not just clear: this is a process-wide switch and FigureRenderer ships in the jar, so
            // leaving it on would silently kill the load-time offers for every tree a host JVM opens afterwards
            // (including later tests in the suite).
            MainFrame.setRenderingOnly( previously_rendering_only );
        }
    }

    private static void applyStyle( final TreePanel tp, final ControlPanel cp, final Spec spec )
            throws IOException {
        if ( spec.style == null ) {
            // the layout of the figure saved with the tree (applied when its tab opened), else the documented default
            final FigureSpec f = FigureSpec.readFrom( tp.getPhylogeny() );
            final Options.PHYLOGENY_GRAPHICS_TYPE g = ( f == null ) ? null : f.layout();
            tp.setPhylogenyGraphicsType( ( g != null ) ? g : Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
        }
        else {
            switch ( spec.style ) {
                case CIRCULAR:
                    tp.setPhylogenyGraphicsType( Options.PHYLOGENY_GRAPHICS_TYPE.CIRCULAR );
                    break;
                case UNROOTED:
                    tp.setPhylogenyGraphicsType( Options.PHYLOGENY_GRAPHICS_TYPE.UNROOTED );
                    break;
                default:
                    tp.setPhylogenyGraphicsType( Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR );
                    break;
            }
        }
        if ( spec.label_direction != null ) {
            tp.getOptions().setNodeLabelDirection( spec.label_direction ); // the render's own Options, nobody's preference
        }
        if ( spec.phylogram != null ) {
            cp.setTreeDisplayType( spec.phylogram.booleanValue() ? Options.PHYLOGENY_DISPLAY_TYPE.UNALIGNED_PHYLOGRAM
                    : Options.PHYLOGENY_DISPLAY_TYPE.CLADOGRAM );
        }
        if ( spec.support ) {
            cp.setCheckbox( DisplayOption.WRITE_CONFIDENCE_VALUES, true );
        }
        if ( spec.branch_lengths ) {
            cp.setCheckbox( DisplayOption.WRITE_BRANCH_LENGTH_VALUES, true );
        }
        if ( COLOR_NONE.equalsIgnoreCase( ( spec.color_by_ref == null ) ? null : spec.color_by_ref.trim() ) ) {
            // -color=none: no Color by at all, whatever the saved figure says and whatever the tree would be
            // coloured by on opening (a figure nobody asked to colour gets no colours and no legend)
            cp.demoSelectColorByProperty( null );
        }
        else if ( !ForesterUtilShim.isEmpty( spec.color_by_ref ) ) {
            // Refuse a ref the tree cannot colour by. Setting it regardless produces an UNCOLOURED figure, exit
            // code 0 and no message -- the worst possible outcome for an unattended pipeline, and a typo away.
            final java.util.List<String> refs = PropertyColorScheme.colorableRefs( tp.getPhylogeny() );
            if ( !refs.contains( spec.color_by_ref ) ) {
                throw new IOException( "cannot colour by \"" + spec.color_by_ref + "\"; this tree offers "
                        + ( refs.isEmpty() ? "no colourable metadata" : refs.toString() ) );
            }
            cp.demoSelectColorByProperty( spec.color_by_ref );
        }
    }

    /** Tiny local helper so this class does not depend on the util package just for an emptiness test. */
    private static final class ForesterUtilShim {

        static boolean isEmpty( final String s ) {
            return ( s == null ) || ( s.trim().length() < 1 );
        }
    }
}
