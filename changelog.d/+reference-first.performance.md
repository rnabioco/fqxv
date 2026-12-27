**Large short-read files get smaller archives.** With more than one chunk of input (about
25 million spots), the default now builds the shared reference from up to 112 million
spots before it codes any, instead of coding early reads against an unfinished reference
and then storing its rewrites. A 30x human genome went from 10.98 to 10.36 GB (sequence
12% smaller), for 7% more time and 11% more CPU. An input just over one chunk takes the
longest in proportion: 40 million spots took 43% more time. Reads waiting to be coded are
now held at two bits a base, so peak memory did not rise (39.9 million KiB, from 42.0).
Smaller files give the same bytes as before, and the format is unchanged. Nothing is
written to the output until that part of the input has been read.
