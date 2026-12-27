## R CMD check results

0 errors | 0 warnings | 1 note

* installed size is about 5Mb: debug information of the compiled code.

## This update

* One test compared coordinates that the next misha release (5.25.0, to be submitted after this
  update) computes differently. It now accepts both, so shaman passes its checks with the current and
  with the next misha.
* Fixes an error in shaman_score_hic_track() for some chromosome lengths.
* Fixes the "native routine registration" note of the two Fedora r-devel checks (forceSymbols = TRUE).
