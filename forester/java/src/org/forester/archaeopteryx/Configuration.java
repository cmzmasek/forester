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
import java.io.InputStream;
import java.io.OutputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Arrays;
import java.util.Hashtable;
import java.util.Properties;
import java.util.SortedMap;
import java.util.TreeMap;
import java.util.prefs.Preferences;

import org.forester.io.parsers.nhx.NHXParser.TAXONOMY_EXTRACTION;
import org.forester.util.ForesterUtil;

/**
 * Holds the runtime look-and-feel theme preference (FlatLaf light/dark), the tip-facing color maps, and the
 * handful of file-reading/overview knobs that {@link TreePanel} and the parsers read directly.
 *
 * <p>Archaeopteryx no longer reads configuration files. The <em>default</em> display settings that used to be
 * copied from here into {@link Options} now live solely in {@code Options.init()} (backed by
 * {@link AptxConstants}) and in the {@link DisplayOption} / {@link NodeMenuEntry} enums, so this class is no
 * longer a defaults-carrier for {@code Options} -- it retains only what is genuinely consumed at runtime.
 */
public final class Configuration {

    /** FlatLaf is the only look-and-feel Archaeopteryx uses (pure Java, identical on every OS); the only
     *  distinction is the light/dark theme. UNKNOWN means "not resolved yet" (see {@link #getUi()}). */
    public enum UI {
        FLAT_LIGHT, FLAT_DARK, UNKNOWN
    }

    static final String PREFS_NODE = "org/forester/archaeopteryx";
    static final String PREFS_KEY_UI = "ui";
    /** The {@link Preferences} node the theme lives in outside the override: {@link #PREFS_NODE}, or a test's own. */
    private static volatile String _prefs_node = PREFS_NODE;
    /** The theme's file in the {@value GuiPreferences#DIR_PROPERTY} folder, while that override is set. */
    static final String UI_FILE = "theme.properties";

    // The node-menu entries and the "Display Data" options are the type-safe enums {@link NodeMenuEntry}
    // and {@link DisplayOption} (they replaced the old positional String[][] clickto_options /
    // display_options arrays and their parallel int index constants).

    private static Hashtable<String, Color> _species_colors;
    private static String DEFAULT_FONT_FAMILY = "";


    private SortedMap<String, Color> _display_colors = null;

    // Read directly by the NH/NHX/Nexus parse path (see Archaeopteryx.main).
    private final boolean _nh_parsing_replace_underscores = false;
    private final TAXONOMY_EXTRACTION _taxonomy_extraction = TAXONOMY_EXTRACTION.NO;

    // Read directly by TreePanel.
    private final int _min_base_font_size = 2;
    private final short _number_of_digits_after_comma_for_branch_length_values = AptxConstants.NUMBER_OF_DIGITS_AFTER_COMMA_FOR_BRANCH_LENGTH_VALUES_DEFAULT;
    private final short _number_of_digits_after_comma_for_confidence_values = AptxConstants.NUMBER_OF_DIGITS_AFTER_COMMA_FOR_CONFIDENCE_VALUES_DEFAULT;
    private final short _ov_max_height = 80;
    private final short _ov_max_width = 80;

    private UI _ui = UI.UNKNOWN;


    static {
        // Every way in -- the application, aptx_render, a viewer embedded in another program, the tests -- draws in
        // the bundled font, so the default is chosen only after it is registered. Archaeopteryx.main registers it
        // earlier too, for its own AWT ordering; registering twice is a no-op. Without this, only the application
        // drew in it and everything else in the first installed family of DEFAULT_FONT_CHOICES (Arial Unicode MS
        // on macOS, Liberation Sans or DejaVu on Linux, Arial on Windows).
        FontResources.registerBundledFonts();
        for (final String font_name : AptxConstants.DEFAULT_FONT_CHOICES) {
            if (Arrays.binarySearch(AptxUtil.getAvailableFontFamiliesSorted(), font_name) >= 0) {
                DEFAULT_FONT_FAMILY = font_name;
                break;
            }
        }
        if (ForesterUtil.isEmpty(DEFAULT_FONT_FAMILY)) {
            DEFAULT_FONT_FAMILY = AptxConstants.DEFAULT_FONT_CHOICES[AptxConstants.DEFAULT_FONT_CHOICES.length - 1];
        }
    }

    public Configuration() {
        // Archaeopteryx no longer reads configuration files; all display settings come from the built-in
        // defaults (Options.init + the DisplayOption enum) and the Settings dialog at runtime.
        setDisplayColors(new TreeMap<String, Color>());
    }

    public void setDisplayColors(final SortedMap<String, Color> display_colors) {
        _display_colors = display_colors;
    }

    private void initSpeciesColors() {
        _species_colors = new Hashtable<String, Color>();
    }



    SortedMap<String, Color> getDisplayColors() {
        return _display_colors;
    }

    /**
     * The one GUI font size, in points, before FlatLaf's user scale factor. FlatLaf's default font is set to it
     * ({@code MainFrame.applyGuiFont}) and every menu, menu item, control-panel widget, dialog and the node menu
     * take their font from there -- the look-and-feel's own face, never a family named here (Christian,
     * 2026-10-27: "the same font for all menus and control panels", "12"). Measured against the 11-point Arial
     * Unicode MS it replaced, on the node-data-editor demo on his Mac: the same 15 px line height, the control
     * panel 168 -> 176 px wide and 1045 -> 1050 px tall, the menu bar 24 -> 22 px. The control panel's glyph
     * icons scale with it (layout 17 -> 18, theme toggle 18 -> 19, P/A/C 20 -> 22 px).
     */
    static int getGuiFontSize() {
        return 12;
    }

    int getMinBaseFontSize() {
        return _min_base_font_size;
    }

    short getNumberOfDigitsAfterCommaForBranchLengthValues() {
        return _number_of_digits_after_comma_for_branch_length_values;
    }

    short getNumberOfDigitsAfterCommaForConfidenceValues() {
        return _number_of_digits_after_comma_for_confidence_values;
    }

    short getOvMaxHeight() {
        return _ov_max_height;
    }

    short getOvMaxWidth() {
        return _ov_max_width;
    }

    Hashtable<String, Color> getSpeciesColors() {
        if (_species_colors == null) {
            initSpeciesColors();
        }
        return _species_colors;
    }

    TAXONOMY_EXTRACTION getTaxonomyExtraction() {
        return _taxonomy_extraction;
    }

    /**
     * Convenience method.
     *
     * @return true if the tree should be drawn as a phylogram (vs. cladogram) by default
     */
    boolean isDrawAsPhylogram() {
        return DisplayOption.DISPLAY_AS_PHYLOGRAM.isCheckedByDefault();
    }

    boolean isEditable() {
        return true;
    }



    boolean isReplaceUnderscoresInNhParsing() {
        return _nh_parsing_replace_underscores;
    }

    /**
     * Returns the resolved look-and-feel selection. When no preference has been set yet
     * ({@code UNKNOWN}), the last theme the user chose at runtime (persisted via
     * {@link java.util.prefs.Preferences}, or in the {@value GuiPreferences#DIR_PROPERTY} folder while that override
     * is set) is used; if none was ever saved, the modern FlatLaf light theme is the default.
     */
    UI getUi() {
        if (_ui == UI.UNKNOWN) {
            _ui = readUiPreference();
        }
        return _ui;
    }

    void setUi(final UI ui) {
        _ui = ui;
    }

    private static UI readUiPreference() {
        try {
            final String saved = savedUiName();
            if (saved != null) {
                final UI ui = UI.valueOf(saved);
                if (ui != UI.UNKNOWN) {
                    return ui;
                }
            }
        } catch (final Exception e) {
            // an invalid or inaccessible preference simply falls through to the default
        }
        return UI.FLAT_LIGHT;
    }

    /**
     * Persists the user's runtime look-and-feel choice so it survives a restart: in {@link Preferences}, or, while the
     * {@value GuiPreferences#DIR_PROPERTY} override moves Archaeopteryx's saved state elsewhere, in a file there.
     */
    static void saveUiPreference(final UI ui) {
        try {
            final Path file = uiFileUnderOverride();
            if (file == null) {
                Preferences.userRoot().node(_prefs_node).put(PREFS_KEY_UI, ui.name());
                return;
            }
            Files.createDirectories(file.getParent());
            final Properties props = new Properties();
            props.setProperty(PREFS_KEY_UI, ui.name());
            try (OutputStream out = Files.newOutputStream(file)) {
                props.store(out, "Archaeopteryx theme");
            }
        } catch (final Exception e) {
            // failing to persist the preference is non-fatal
        }
    }

    /** Test hook: keeps the theme, outside the override, in the {@link Preferences} node {@code node} instead of
     *  {@link #PREFS_NODE} (null: back to it), so that a test can stand in for the user's own store without it. */
    static void usePreferencesNodeForTest(final String node) {
        _prefs_node = (node == null) ? PREFS_NODE : node;
    }

    /** The saved theme's name, or null when none is saved. Read from {@link Preferences}, or, while the
     *  {@value GuiPreferences#DIR_PROPERTY} override is set, from {@link #UI_FILE} in that folder. */
    private static String savedUiName() throws Exception {
        final Path file = uiFileUnderOverride();
        if (file == null) {
            return Preferences.userRoot().node(_prefs_node).get(PREFS_KEY_UI, null);
        }
        if (!Files.isRegularFile(file)) {
            return null;
        }
        final Properties props = new Properties();
        try (InputStream in = Files.newInputStream(file)) {
            props.load(in);
        }
        return props.getProperty(PREFS_KEY_UI);
    }

    /**
     * Where the theme lives while the {@value GuiPreferences#DIR_PROPERTY} override is set (null when it is not).
     * That override moves ALL of Archaeopteryx's saved state together -- the display settings, recent files,
     * directories and caches -- so that the test suite, the sabotage harness and aptx_render neither read nor change
     * the user's; the theme, kept in {@link Preferences}, had escaped it, and the suite left every developer's saved
     * theme at Light (five tests reset to defaults). It moves with the rest now. A GUI started with the override
     * therefore keeps its theme in that folder too, and a theme saved earlier in {@link Preferences} is not carried
     * over (the override is a switch for developers and tools; no user documentation names it).
     */
    private static Path uiFileUnderOverride() {
        final String override = System.getProperty(GuiPreferences.DIR_PROPERTY);
        if ((override == null) || override.trim().isEmpty()) {
            return null;
        }
        return Paths.get(override.trim(), UI_FILE);
    }

    boolean isValidatePhyloXmlAgainstSchema() {
        return true;
    }


    static String getDefaultFontFamilyName() {
        return DEFAULT_FONT_FAMILY;
    }

}
