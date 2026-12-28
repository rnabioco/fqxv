**`compress` no longer waits for the MD5s it records.** What the hashing falls behind on, it reads
again from the input file. Only for input from a pipe does compression keep to the speed of MD5.
