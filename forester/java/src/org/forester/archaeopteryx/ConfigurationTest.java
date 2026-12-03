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
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.prefs.Preferences;

import org.forester.io.parsers.nhx.NHXParser.TAXONOMY_EXTRACTION;

/**
 * Unit tests for {@link Configuration}. Archaeopteryx no longer reads configuration files, so the
 * (now sole, no-argument) constructor must simply produce the built-in defaults. This is headless
 * and runs as part of the suite via {@link #test()}.
 */
public final class ConfigurationTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "Configuration: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        return testDefaults() & testOptionEnums() & testThemeStores();
    }

    private static boolean fail( final String message ) {
        System.out.println( "  [ConfigurationTest] " + message );
        return false;
    }

    /**
     * Where the saved theme lives. Outside the {@value GuiPreferences#DIR_PROPERTY} override: in {@link Preferences},
     * read and written there. With the override set -- the test suite, the sabotage harness, aptx_render -- in a file
     * in that folder, like every other piece of saved state, and the user's own store is neither read nor written
     * (before, the suite left every developer's saved theme at Light). The user's store is stood in for by a scratch
     * {@link Preferences} node ({@link Configuration#usePreferencesNodeForTest}), which holds a theme that is NOT the
     * default whenever a read from it must show: the user's real theme is never touched, mutated code or not.
     */
    private static boolean testThemeStores() {
        final String prev_override = System.getProperty( GuiPreferences.DIR_PROPERTY );
        final String scratch = Configuration.PREFS_NODE + "-test-" + System.nanoTime();
        final Preferences user = Preferences.userRoot().node( scratch );
        Configuration.usePreferencesNodeForTest( scratch );
        Path dir = null;
        boolean ok = true;
        try {
            dir = Files.createTempDirectory( "aptx-theme-test" );
            System.setProperty( GuiPreferences.DIR_PROPERTY, dir.toString() );
            // (1) the override set, nothing saved in its folder, Dark in the user's store: the default, Light
            user.put( Configuration.PREFS_KEY_UI, Configuration.UI.FLAT_DARK.name() );
            if ( new Configuration().getUi() != Configuration.UI.FLAT_LIGHT ) {
                ok = fail( "with the override set and nothing saved in its folder the theme must be the default, Light, "
                        + "not the user's own Dark: got " + new Configuration().getUi() );
            }
            // (2) saving with the override set writes the folder and leaves the user's store alone
            Configuration.saveUiPreference( Configuration.UI.FLAT_LIGHT );
            if ( !Configuration.UI.FLAT_DARK.name().equals( user.get( Configuration.PREFS_KEY_UI, null ) ) ) {
                ok = fail( "saving the theme with the override set changed the user's own: Dark -> "
                        + user.get( Configuration.PREFS_KEY_UI, null ) );
            }
            if ( !Files.isRegularFile( dir.resolve( Configuration.UI_FILE ) ) ) {
                ok = fail( "saving the theme with the override set must write " + Configuration.UI_FILE + " there" );
            }
            // (3) ...and reads it back from there: Dark saved in the folder, Light in the user's store
            user.put( Configuration.PREFS_KEY_UI, Configuration.UI.FLAT_LIGHT.name() );
            Configuration.saveUiPreference( Configuration.UI.FLAT_DARK );
            if ( new Configuration().getUi() != Configuration.UI.FLAT_DARK ) {
                ok = fail( "with the override set the theme must be read from its folder: saved Dark there, read "
                        + new Configuration().getUi() );
            }
            // (4) without the override: the user's store, both ways
            System.clearProperty( GuiPreferences.DIR_PROPERTY );
            user.put( Configuration.PREFS_KEY_UI, Configuration.UI.FLAT_DARK.name() );
            if ( new Configuration().getUi() != Configuration.UI.FLAT_DARK ) {
                ok = fail( "without the override the theme must be read from Preferences: Dark there, read "
                        + new Configuration().getUi() );
            }
            Configuration.saveUiPreference( Configuration.UI.FLAT_LIGHT );
            if ( !Configuration.UI.FLAT_LIGHT.name().equals( user.get( Configuration.PREFS_KEY_UI, null ) ) ) {
                ok = fail( "without the override saving the theme must write Preferences: Light saved, there "
                        + user.get( Configuration.PREFS_KEY_UI, null ) );
            }
            return ok;
        }
        catch ( final Exception e ) {
            e.printStackTrace();
            return fail( "unexpected " + e );
        }
        finally {
            Configuration.usePreferencesNodeForTest( null );
            if ( prev_override == null ) {
                System.clearProperty( GuiPreferences.DIR_PROPERTY );
            }
            else {
                System.setProperty( GuiPreferences.DIR_PROPERTY, prev_override );
            }
            try {
                user.removeNode();
                Preferences.userRoot().flush();
            }
            catch ( final Exception e ) {
                System.out.println( "  [ConfigurationTest] could not remove the scratch node " + scratch + ": " + e );
            }
            if ( dir != null ) {
                final File[] files = dir.toFile().listFiles();
                if ( files != null ) {
                    for( final File f : files ) {
                        f.delete();
                    }
                }
                dir.toFile().delete();
            }
        }
    }

    /**
     * The node-menu entries and "Display Data" options are the type-safe enums {@link NodeMenuEntry} /
     * {@link DisplayOption} (they replaced the old fragile positional {@code String[][]} arrays + parallel
     * int index constants, so the previous alignment guard is obsolete). Spot-check that each enum carries a
     * title and that a couple of representative default states are correct, and that the removed actions/
     * options ("Launch BLAST", "Binary Characters", "Vector Data", ...) are gone -- "Open PDB", removed with them
     * in 0.11.80, is back (2026-11-06) as {@link NodeMenuEntry#OPEN_PDB_WEB}.
     */
    private static boolean testOptionEnums() {
        if ( !"Display Node Data".equals( NodeMenuEntry.DISPLAY_NODE_DATA.title() )
                || !"Ladderize Subtree".equals( NodeMenuEntry.ORDER_SUBTREE.title() )
                || !"Open PDB".equals( NodeMenuEntry.OPEN_PDB_WEB.title() )
                || !"Open Taxonomy DB".equals( NodeMenuEntry.OPEN_TAX_WEB.title() ) ) {
            return false;
        }
        for ( final NodeMenuEntry o : NodeMenuEntry.values() ) {
            if ( ( o.title() == null ) || o.title().isEmpty() ) {
                return false;
            }
            // the removed BLAST action must be gone
            if ( "Launch BLAST".equals( o.title() ) ) {
                return false;
            }
        }
        // DefaultState replaces the old "yes"/"no"/"?" third column
        if ( !DisplayOption.SHOW_NODE_NAMES.isCheckedByDefault()
                || DisplayOption.SHOW_DOMAIN_ARCHITECTURES.isCheckedByDefault()
                || !DisplayOption.DISPLAY_AS_PHYLOGRAM.isGuessedByDefault() ) {
            return false;
        }
        for ( final DisplayOption o : DisplayOption.values() ) {
            if ( ( o.title() == null ) || o.title().isEmpty() ) {
                return false;
            }
            // the removed display features must be gone
            final String t = o.title();
            if ( "Binary Characters".equals( t ) || "Binary Char Counts".equals( t ) || "Vector Data".equals( t )
                    || "Relation Confidence".equals( t ) || "Multiple Seq Alignment".equals( t )
                    || "Taxonomy Images".equals( t ) ) {
                return false;
            }
        }
        return true;
    }

    /**
     * The no-arg constructor yields the built-in defaults (no file is read). Configuration no longer seeds
     * {@link Options} (those display defaults now live solely in {@code Options.init()} / the enums), so this
     * only exercises the surface Configuration still owns: XSD validation, the tip-color map, the parse-time
     * taxonomy-extraction knob, and the editable / draw-as-phylogram convenience.
     */
    private static boolean testDefaults() {
        final Configuration c = new Configuration();
        // phyloXML XSD validation defaults on and can no longer be switched off (the only switch
        // was the removed config-file parser), so it must be true.
        if ( !c.isValidatePhyloXmlAgainstSchema() ) {
            return false;
        }
        // the display-color map is still initialized (TreeColorSet reads it) but, with no parser to
        // populate it, must be empty.
        if ( ( c.getDisplayColors() == null ) || !c.getDisplayColors().isEmpty() ) {
            return false;
        }
        if ( c.getTaxonomyExtraction() != TAXONOMY_EXTRACTION.NO ) {
            return false;
        }
        // trees are editable by default; the default display type is a cladogram (phylogram is only GUESSed)
        if ( !c.isEditable() || c.isDrawAsPhylogram() ) {
            return false;
        }
        return true;
    }

    private ConfigurationTest() {
    }
}
