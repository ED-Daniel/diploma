# Quantifying the Wrong-Key Noise Floor in Differential Cryptanalysis: An Exhaustive Study on a Reduced-Scale GOST Cipher

## Abstract

A cryptanalyst evaluating the security of a block cipher using differential cryptanalysis considers the ratio of how often a correct candidate to a subkey corresponds to a suitable differential, versus how often an incorrect candidate does so. The frequency often corresponds to a 2^-n occurrence for an n bit block; this floor of expected noise represents incorrect trials. It becomes randomized when applying an incorrect partial decryption. Under review is currently an experiment testing this fundamental assumption of randomness of Mini-Gost system, a reduced-scale Feistel system with a 16-bit block and 32bit user key. This provides the ability to exactly generate all codebook candidates on each of 2^17 distinct keys, the optimal 10-round differential can be ascertained; the 2^16 candidates that comprise the last 2 round's subkeys explored; and finally, recording their respective mean counter (of all incorrect guesses of the remaining 2^16 − 1 guesses). Initial measurements indicate the noise floor is higher than the expected figure, in particular an average higher factor of 1.49 - and of as much as 12 - for individual candidates which causes an equivalent degrading of performance of the effective signal-to-noise ratio.

**Keywords:** Differential cryptanalysis; Block ciphers; GOST; wrong-key assumption; signal-to-noise ratios; Feistel networks; Reduced-scale ciphers.

## 1. Introduction

A block cipher is used for modern symmetric encryption, and one whose resistance to known methods has been estimated rather than being proven. Cryptanalysis is one method of trying to estimate this, and the other, besides linear cryptanalysis, is differential cryptanalysis [1] [2], which was introduced by Biham and Shamir. Usually, a safety margin is produced by calculating the probability of a best differential characteristic and that more data input into a chosen plaintext is needed to produce an attack than is reasonably able to be obtained [3] [4].

Unfortunately, this argument is subject to a second magnitude which hardly anyone has examined. Attacking on the final rounds implies partially deciphering every plaintext/ciphertext pair under each candidate subkey and incrementing counts for pairs whose difference matches prediction. The correct candidate gets count increments at the rate of the differential probability while incorrect candidates are assumed to do so at an average rate of 2^-n for an n-bit block cipher. This assumption, the wrong key randomisation hypothesis, is the basis of standard data complexity and success probability estimations [5].

Checking the hypothesis directly is difficult. Assuming the hypothesis without checking it is the norm [6].

Therefore, the problem this project addresses is that no direct empirical evidence exists to show how large the noise floor is. The aim is to measure the noise floor exactly on a cipher that is small enough for exact enumeration and then show whether the resulting signal-to-noise ratio agrees with theory. The resulting four objectives are to implement a reduced scale Feistel cipher with an exact search, to define a measure for the signal to noise ratio for a key, to perform this measurement across a large sample of random keys encrypting three volumes of chosen-plaintext and finally to report on the resulting distribution and any structure.

## 2. Related Work

Lai, Massey and Murphy, using the concept of Markov cipher and the stochastic equivalence approximation approach under which the key-averaged differential probability becomes approximately equal to what is obtained for any particular key provided a foundation for the attack, later Nyberg and Knudsen obtained provable upper bounds for the constructions using Feistel ciphers [3] [4].

Daemen and Rijmen analysed correlation and differential distributions depending on a fixed key and found that these could diverge from their expected distributions [6].

The success of attacks was statistically treated by Selçuk, who provided the formulae for success probability and advantage in the linear attack and also the differential set up [5]. However, it assumes that incorrect candidates behave like independent random variables distributed uniformly according to 2^-n. The relationship between differential statistics and linear statistics was subsequently treated by Blondeau and Nyberg [7], but again assuming randomisation.

Work on GOST family is centered on investigation of the full standard: Isobe presents a single key attack based on self similarity of the key-schedule, results that were further improved by Dinur, Dunkelman and Shamir [8] [9].

This technique was first used by Cid, Murphy and Robshaw in construction of small models of AES based on the idea that properties which cannot be computed exactly at full scale can be computed exactly on a small scale [11]. Lipmaa and Moriai analysed differential properties of addition modulo 2^n [12], which matters here because the block cipher mentioned above combines modular addition with exclusive or, and this renders key-independent properties unreliable.

So the existing literature either takes the randomisation hypothesis as a given or analyses the analytic side of the signal and makes assumptions about its form; it does not do an exhaustive, accurate measurement of the whole wrong-key counter distribution.

## 3. Methods

### 3.1 Cipher under study

Mini-GOST is a small Feistel-cipher built on similar principles as GOST [10]. Its block is 16 bits and key is 32 bits, divided into 4 bytes K1 to K4. Round count is 12, round function is g(k, x) = ROTL8(PI((x+k) mod 256), 5), where PI is a bytewise substitution built on two 4-bit substitutions and ROTL8 shifts left. Round change (L, R) to (R ⊕ g(k, L), L); key sequence is K1 K2 K3 K4 K1 K2 K3 K4 K4 K3 K2 K1; in the last round halves swap positions.

### 3.2 Decomposition and differential search

The cipher is decomposed as π = π″ ∘ π′, where π′ is the first ten rounds and π″ the remaining two rounds with the last exchange. The map π″ depends only on K1 and K2. For a fixed key, the exact differential probability of the prefix is P(α, β) = 2^-16 · |{x : π′(x) ⊕ π′(x ⊕ α) = β}|, and the pair (A, B) maximising it is found by checking every nonzero α and β.

### 3.3 Counter construction

Canonical pairs (x, x ⊕ A) for which x < x ⊕ A are generated, and there are 2^15 such pairs. M samples are taken from these pairs without replacement using a Fisher-Yates shuffle, so that no pair occurs twice in either order. Inverting the last two rounds under a candidate subkey pair, the recovered difference is checked against B, which gives the statistic S(K′) = M^-1 · |{pairs whose recovered difference equals B}|.

Two quantities are extracted. When the full material is used, S_true = S(K1, K2) = P(A, B) identically, and this can be used as a consistency check. The noise floor S̄ is S(K′) averaged over the 2^16 − 1 incorrect candidates.

### 3.4 Principal measure

The primary number is the mean of the ratio R = K^-1 · Σ_k P(A, B)(k) / S̄(k), where the ratio was obtained first separately for each key and then averaged. This is different from the ratio of the two means since Jensen's inequality shows that the expectation of the reciprocal is greater than the reciprocal of the mean, and hence both results are provided.

Three different volumes of data were evaluated over a nested sample range in a single differential search, for M = ⌈1 / P(A, B)⌉, M = ⌈10 / P(A, B)⌉ and M = 2^15.

### 3.5 Validation and scale

The correctness can be verified in three ways: inversion of the last two rounds under the actual subkeys always reproduces the ten-round prefix for all 65536 blocks; the identity S_true = P(A, B) is preserved; and a reimplementation in a further programming language provides identical counter arrays without any variation. The experiment covers 2^17 = 131072 different keys using a repeated-rejection technique, each trial costing approximately 0.68 seconds.

## 4. Results

The average noise floor measured with the complete material is 2^-15.423, contrasting with the theoretical approximation of 2^-16. This measured floor therefore surpasses the projected figure by approximately 1.4915 times, with a 95% confidence interval of ±0.0032. Notably, this discrepancy is not isolated, since almost 94.5% of these keys show a floor exceeding theoretical expectations. Furthermore, the observed distribution shows a significant upward skew, in which 2.21% of keys display floors over three times the predicted value, with the highest measurement reaching 12.25 times the figure.

The values of R are equal to 31.14 ± 0.10, 26.46 ± 0.05 and 26.24 ± 0.05 respectively for the three volumes of material, and their corresponding ratios of means are 24.74, 24.69 and 24.68. The constant nature of the ratio confirms the theory stating that the noise floor does not vary as quantity of material varies, since each per candidate statistic is an unbiased estimator whose expected value is independent of M. The higher value for the smallest volume of material was caused by the variance in the estimators rather than by any quality of the cipher.

A quantity that does depend on the volume of material is the ratio of the estimate for the signal to the maximum, not the mean, wrong-key counter, which increases respectively from 0.484 to 1.322 and 1.404 across the three volumes of material as the maximum concentrates.

For approximately 1.92% of keys, the optimal output difference B has zero as the upper byte. The filtering condition then forces the two recovered left halves to be the same, the contribution of the second subkey cancels, and therefore the value of the counter becomes fixed across all 256 values for that subkey and nothing is left about K2. The noise floor for such keys is much higher, 4.045 times the theoretical value compared with 1.441 for the others, and therefore all measures are reported for the entire sample, for the sub-sample of keys not falling into this category, and for those which are affected.

## 5. Conclusion

The current piece proposes a way of testing the wrong-key randomisation hypothesis in differential cryptanalysis against experiment.

So far, evidence suggests that the noise floor assumed by standard analysis is optimistic. The floor, observed at 131072 keys, exceeds 2^-16 by a factor of 1.49 on average and by a value of as much as 12 for keys in a worst-case scenario. Since the security margin claimed for a differential attack depends on the difference between the signal and the noise, an underestimated floor suggests that the margin has consequently been over-estimated. An interesting by-product of this analysis is that it provides a specific class of keys, about 1.92% of the total number of keys, for which the attack will fail to retrieve one of two target subkeys.

It is important to admit that the findings have limitations. Knowledge of the key is required to pick the perfect differential in the first place and although this is fine for measurement of a structural property it is not a situation that the adversary is subject to. Also the findings are of a single reduced-scale construction; the mapping onto ciphers of any practically used length still has to be established.

Future work will follow three directions: an analysis explaining this excess, conjectured to arise because an output difference chosen because it has a high probability may retain a higher probability even under the wrong partial decryption, comparison with the corresponding linear attack for the same cipher and finally whether this effect is present in reduced scaled variants of other designs.

## References

[1] E. Biham and A. Shamir, "Differential cryptanalysis of DES-like cryptosystems," *J. Cryptology*, vol. 4, no. 1, pp. 3–72, 1991.

[2] M. Matsui, "Linear cryptanalysis method for DES cipher," in *Advances in Cryptology — EUROCRYPT '93*, Lecture Notes in Computer Science, vol. 765. Berlin, Germany: Springer, 1994, pp. 386–397.

[3] X. Lai, J. L. Massey, and S. Murphy, "Markov ciphers and differential cryptanalysis," in *Advances in Cryptology — EUROCRYPT '91*, Lecture Notes in Computer Science, vol. 547. Berlin, Germany: Springer, 1991, pp. 17–38.

[4] K. Nyberg and L. R. Knudsen, "Provable security against a differential attack," *J. Cryptology*, vol. 8, no. 1, pp. 27–37, 1995.

[5] A. A. Selçuk, "On probability of success in linear and differential cryptanalysis," *J. Cryptology*, vol. 21, no. 1, pp. 131–147, 2008.

[6] J. Daemen and V. Rijmen, "Probability distributions of correlation and differentials in block ciphers," *J. Math. Cryptology*, vol. 1, no. 3, pp. 221–242, 2007.

[7] C. Blondeau and K. Nyberg, "New links between differential and linear cryptanalysis," in *Advances in Cryptology — EUROCRYPT 2013*, Lecture Notes in Computer Science, vol. 7881. Berlin, Germany: Springer, 2013, pp. 388–404.

[8] T. Isobe, "A single-key attack on the full GOST block cipher," in *Fast Software Encryption (FSE 2011)*, Lecture Notes in Computer Science, vol. 6733. Berlin, Germany: Springer, 2011, pp. 290–305.

[9] I. Dinur, O. Dunkelman, and A. Shamir, "Improved attacks on full GOST," in *Fast Software Encryption (FSE 2012)*, Lecture Notes in Computer Science, vol. 7549. Berlin, Germany: Springer, 2012, pp. 9–28.

[10] *GOST 28147-89. Information Processing Systems. Cryptographic Protection. Cryptographic Transformation Algorithm*, USSR State Standard, Moscow, USSR, 1989.

[11] C. Cid, S. Murphy, and M. J. B. Robshaw, "Small scale variants of the AES," in *Fast Software Encryption (FSE 2005)*, Lecture Notes in Computer Science, vol. 3557. Berlin, Germany: Springer, 2005, pp. 145–162.

[12] H. Lipmaa and S. Moriai, "Efficient algorithms for computing differential properties of addition," in *Fast Software Encryption (FSE 2001)*, Lecture Notes in Computer Science, vol. 2355. Berlin, Germany: Springer, 2002, pp. 336–350.
