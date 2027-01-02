**Less allocation in long-read compression**. Alignment and minimizer buffers are now reused per
thread, and one-base gaps skip the DP. On a Revio HiFi run, a musl build compressed about twice
as fast; glibc builds changed little. Archives are byte-identical.
