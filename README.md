# readreplay
Keep raw reads, not cleaned copies. readreplay stores a compact mask (~0.4 bytes per read pair) recording which pairs survived trimming and host removal and how much was trimmed, then replays the cleaned reads on demand as a checksum-verified stream into downstream tools. KneadData-compatible; cuts storage about 300-fold.
