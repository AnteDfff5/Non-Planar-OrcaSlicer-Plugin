# Translating the plugin's windows

One file per language, named as OrcaSlicer names it: `es.po`, `de.po`, `pt_BR.po`. The plugin follows OrcaSlicer's language by
itself. A text without a translation shows in English, so you can send a part of it and add more later.

**To start:** copy `nonplanar.pot` to `es.po` (your language), or open it in [Poedit](https://poedit.net) (free) and choose
*Create new translation*. Any text editor works too: write between the quotes of `msgstr`.

```
#. what the head check does          <- a note for you
#: Settings window                   <- where it shows
msgid "Warn"
msgstr "Avisar"
```

**Your name:** write it after `Last-Translator:` at the top. The plugin shows it at the end of its *Advanced* tab, and the
Credits name you. An address in `< >` isn't shown; you can leave it out.

**Rules** (a text that breaks one of the first three shows in English):

1. Keep `{0}`, `{1}`: numbers and names go there. You may change their order.
2. Keep the tags: `<b>Save</b>` stays bold, `<code>np:</code>` stays as it is.
3. A name that ends in a unit keeps one at the end: `Line width (mm)` → `Ancho de línea (mm)`.
4. Use OrcaSlicer's own words for its things. They are in
   [its translation](https://github.com/OrcaSlicer/OrcaSlicer/tree/main/localization/i18n).
5. These stay in English, because OrcaSlicer shows them so: *Non-planar*, *Non-planar settings* and *Cut planes* when the text
   speaks of OrcaSlicer's Space menu. Names that start with `np:` are code.
6. Short is good: a name of a setting has about 25 letters of room before it goes onto a second line.
7. `search words for Find` are not shown. Write the words people would type.
8. One text, one translation: numbers like `{0} parts` need a wording that is right for every number from 2 on.

**To see it:** put your file in this folder of the plugin's source, run `python3 build_plugin.py`, and install the
`dist/nonplanar_orca_plugin.py` it writes in OrcaSlicer, set to your language.

**To send it:** a pull request with the one file, or the file in an issue (zipped). Messages after slicing and the ones Python
writes are still in English; they come later.

When the English changes, your translation stays. A text that changed a little is marked `fuzzy` and shows in English until you
have looked at it (Poedit: *Needs work*).
