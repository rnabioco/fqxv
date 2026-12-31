**Progress no longer runs into reads shown on the terminal.** `decompress -Z` draws no
progress when its stdout is a pipe or a terminal, where `| head` or `| less` would share
the screen with it. The summary still prints, and `-Z > file` keeps the progress bar.
