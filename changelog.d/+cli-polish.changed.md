**Tidier logs, help and progress** (#466). Warnings read `warning: …` everywhere, and redirected logs have no
color codes. Help is wrapped at the width of the terminal, up to 100 columns, with the global options in a section of their own. `info` lists what the
archive holds before how it is coded. The progress bar says when all input is read and coding goes on,
and `verify` and `info --stats` show that they are working.
