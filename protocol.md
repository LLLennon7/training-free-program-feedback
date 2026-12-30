# Dataset and implementation notes

## Text

The BEIR packages used here contain 5,183 SciFact and 3,633 NFCorpus documents. The SciFact and NFCorpus source archives had MD5 checksums 5f7d1de60b170fc8027bb7898e2efca1 and a89dba18a62ef92f7d323ec890a0d38d respectively. EWT and GUM were taken from Universal Dependencies 2.19 at revisions 6b021622 and e92f501b. Text normalization, split sizes and metrics appear in Section 3.

For lexical retrieval the index concatenated titles and abstracts, normalized Unicode with NFKC, lowercased and tokenized into alphanumeric runs. The initial BM25 tie rule used ascending string document identifiers. The final tie rule followed the original rank. The auxiliary reciprocal-rank fusion baseline combines BM25 and character 3-to-5-gram cosine ranks with offset 60. The pseudo-relevance feedback baseline adds at most ten terms from the top five documents and averages original and expanded scores. The two rule-based segmenters used the same normalized inputs. The spaCy Sentencizer ran in a blank English pipeline and PySBD used character spans.

Generation and selection used separate data. At most the three preceding candidates in the same strategy and block were visible. The score field was null in H. G rotated valid scores left by one place, leaving invalid records without scores. In G the score was hidden if only one entry was valid. The selection winner on the source partition was reused on transfer.

The S3 analysis examines a rule that accepts a break after a period only when the next alphanumeric character is uppercase or numeric. All six selected V implementations included conditional exceptions for lowercase starts after ordinary periods. Three used document-level capitalization evidence and local cues. The others used local checks, including word forms and abbreviation tests. The six H implementations retained the ordinary-period restriction. Other branches changed at the same time. These are retrospective observations from source inspection, separate from the count-based replay.

## Bearings

D is the development set of six Paderborn bearings. T1 has six other bearings and P has fourteen additional bearings. The healthy, inner and outer class counts by physical unit are 2/2/2 in D and T1, and 2/5/7 in P. The four settings are N15_M07_F10, N09_M07_F10, N15_M01_F10 and N15_M07_F04. Each contributes repetitions 1 through 5. The bearing housing channel was resampled from 64 kHz at ratio 2/5. T2 used X-axis recordings of HUSTbearing at motor settings 20, 25, 30, 35, 40, 60, 65, 70, 75 and 80 Hz, at 25.6 kHz. Its physical class counts are 1/2/2. O used the accelerometer in Ottawa UORED-VAFCLS version 5, resampled from 42 kHz at ratio 64/105, with 5/5/5 physical units. The input rolling-element count is eight for Paderborn and Ottawa and nine for HUST.

All file scores use complete one-second windows starting at zero, with the final incomplete interval discarded. File ties favor healthy, then inner, then outer. The supervised reference normalizes each window by centering and dividing by RMS plus 0.000001. Its convolution widths are 33, 9 and 5 with strides 8, 4 and 2. Training used seed 261230 and the final epoch. The same trained reference was reused in the follow-up.

## Motion

The CMU split used the motion prediction data release at revision f27ccb4ed5b0568cde2b7cf096dd2683c901b4d8 of the Convolutional Sequence to Sequence Model for Human Dynamics repository and the MSR-GCN implementation at revision 1fb4d4fd89c9bf44c96f459bece1daacf644dbcc. The eight actions and window counts appear in Figure 3. After forward kinematics and temporal subsampling, windows advance by one frame within files. The direct joint indices are 3, 4, 5, 6, 9, 10, 11, 12, 14, 15, 17, 18, 19, 21, 22, 23, 25, 26, 28, 30, 31, 32, 34, 35 and 37, counted from zero.

For LaFAN1 the protocol takes 75-frame windows at stride 40. The history is the initial 50 frames or its final ten frames and both predict the same next 25 frames. Empty slots in the adapted skeleton and positions fixed relative to the root are excluded from scoring. No future target pose is supplied.
