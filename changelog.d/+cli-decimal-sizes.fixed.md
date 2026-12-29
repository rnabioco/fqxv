**One definition of MB, and correct speed for piped input** (#466). `info` and `--estimate` called
1,048,576 bytes a MB and the summaries 1,000,000; all sizes are decimal now, and summaries no longer repeat them
in MiB. This changes `file_size_human` in `info --json`; every byte count is as before. The speed of compressing standard
input was measured against the archive, and the ratio left out. Both now use the bytes read.
An archive larger than its input is reported as `5458.0% larger` and not as `-5458.0% saved`.
