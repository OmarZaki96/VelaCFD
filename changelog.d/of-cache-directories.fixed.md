- CI's OpenFOAM result cache keys runs on the case's directories too
  (empty ones included) and replays the directories a run created or
  removed, so cases that differ only by an empty directory no longer share
  a result.
