The reorder reference decoder refuses a contig-length stream longer than its contig
count allows, so a few damaged bytes can no longer make it unpack megabytes first.
