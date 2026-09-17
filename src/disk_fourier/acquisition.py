"""SDSS DR17 image acquisition and cutouts.

Will do:
- Build frame URLs from run, rerun, camcol and field; download with streaming
  requests, timeouts, retries with exponential backoff, and at most 2 requests
  per second.
- Cut a per-galaxy stamp plus a sigma map, keep the URL manifest, and delete
  the full frames afterwards when keep_frames is false (laptop disk is tight).
- Write to data/raw/, which is read-only once written.

Nothing here is implemented yet.
"""
