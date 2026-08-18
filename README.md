This Python script uses Biopython to design PCR primers. It trims input DNA sequences from the 3' end until the melting temperature (calculated using the Wallace rule) falls within a target range of 62–74°C and ends with a G or C base (GC clamp). Fixed adapter prefixes are then added, and the resulting forward and reverse primers along with their temperatures are exported to an Excel file.






