"""Bridge Gate's old per-thread counts and its new total-primary API."""


def set_source_counts(source, events_per_thread, threads):
    if 'number_of_primaries' in getattr(source, 'user_info', {}):
        source.number_of_primaries = events_per_thread * threads
    else:
        source.n = events_per_thread
