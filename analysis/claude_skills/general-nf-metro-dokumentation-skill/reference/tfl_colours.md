# London line colours (TfL colour standard)

| line | hex | note |
|---|---|---|
| **Central (red)** | **`#DC241F`** | **single-nuclei RNA-seq line in this project** (TfL corporate value `#E32017`) |
| District (green) | `#00782A` | the District line is GREEN on the tube map (Wikipedia value `#007D32`) |
| Circle (yellow) | `#FFD300` | |
| Piccadilly (dark blue) | `#003688` | |
| Victoria (light blue) | `#0098D4` | |
| Northern (black) | `#000000` | |
| Jubilee (grey) | `#A0A5A9` | |
| Bakerloo (brown) | `#B36305` | |
| Metropolitan (magenta) | `#9B0056` | |
| Hammersmith & City (pink) | `#F3A9BB` | |
| Waterloo & City (turquoise) | `#95CDBA` | |
| Elizabeth (purple) | `#6950A1` | |
| DLR (teal) | `#00A4A7` | |
| London Overground (orange) | `#EE7C0E` | |

The request "same red as London's District line" refers to the red line; the District line itself is green.
The single-nuclei colour is one setting (`SN_COLOUR` in the spec): Central red `#DC241F` by default, District green `#00782A`
if the green line was meant.

Line styles: solid = selected path; `dotted` = option tested, not used (spur ends level with the selected option);
`dashed` = secondary mode computed alongside, or an alternative ending at a terminus. Same colour as the parent line.
