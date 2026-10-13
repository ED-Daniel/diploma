# Quantifying the Wrong-Key Noise Floor in Differential Cryptanalysis: An Exhaustive Study on a Reduced-Scale GOST Cipher

## Abstract

Differential cryptanalysis evaluates the security of a block cipher by comparing the frequency with which a correct subkey candidate satisfies a chosen differential against the frequency expected from incorrect candidates. The latter quantity, commonly termed the noise floor, is almost universally assumed to equal 2^−n^ for an n-bit block, on the grounds that an incorrect partial decryption randomises the recovered difference. The present proposal describes an experimental study that tests this assumption exhaustively on Mini-GOST, a reduced-scale Feistel cipher with a 16-bit block and a 32-bit key whose small state permits complete enumeration of the codebook. For each of 2^17^ distinct keys, the optimal ten-round differential is computed exactly, all 2^16^ candidate values of the two final round subkeys are examined, and the mean counter obtained by the 2^16^ − 1 incorrect candidates is recorded. Measurements completed to date indicate that the observed noise floor exceeds its theoretical value by a factor of approximately 1.49 on average, and by as much as 12 for individual keys, which reduces the effective signal-to-noise ratio accordingly.

**Keywords:** differential cryptanalysis; block ciphers; GOST; wrong-key randomisation hypothesis; signal-to-noise ratio; Feistel networks; reduced-scale ciphers.

## I. Introduction

Modern symmetric encryption relies on block ciphers whose resistance to known analytical techniques is estimated rather than proven. Differential cryptanalysis, introduced by Biham and Shamir [1], remains one of the two principal tools for such estimation, alongside linear cryptanalysis [2]. A security margin is ordinarily established by bounding the probability of the best differential characteristic and demonstrating that the resulting attack would require more data than is practically obtainable [3], [4].

This argument depends on a second quantity that receives considerably less attention. An attack on the final rounds partially decrypts every ciphertext pair under each candidate subkey and counts the pairs whose recovered difference matches the prediction. The correct candidate accumulates counts at a rate equal to the differential probability, whereas incorrect candidates are assumed to do so at a rate of 2^−n^ for an n-bit block. This assumption, the wrong-key randomisation hypothesis, underlies standard estimates of data complexity and success probability [5].

The hypothesis is difficult to verify directly. For a 64-bit or 128-bit block, neither the exact differential probability nor the exact distribution of wrong-key counters can be enumerated, so both must be approximated by sampling or by analytical modelling. The hypothesis is consequently adopted without measurement, although fixed-key differential behaviour has been shown to deviate substantially from key-averaged predictions [6].

The problem addressed by this project is accordingly the absence of direct empirical evidence concerning the magnitude of the wrong-key noise floor. The aim is to measure that floor exactly on a cipher sufficiently small to permit exhaustive computation, and to determine how the resulting signal-to-noise ratio compares with the theoretical prediction. Four objectives follow: to implement a reduced-scale Feistel cipher with an exact differential search; to define a per-key measure of the signal-to-noise ratio; to evaluate it over a large sample of keys and three volumes of chosen-plaintext material; and to characterise the distribution of the results, including any structural anomalies.

## II. Related Work

The framework for analysing differential attacks was established by Lai, Massey, and Murphy, who introduced the Markov cipher together with the hypothesis of stochastic equivalence [3], under which the key-averaged differential probability approximates the probability obtained for any particular key. Nyberg and Knudsen subsequently derived provable upper bounds for certain Feistel constructions [4].

Several studies have questioned how closely fixed-key behaviour follows key-averaged predictions. Daemen and Rijmen demonstrated that, for a fixed key, the distributions of correlations and differentials may deviate considerably from their expected values [6]. Their analysis nevertheless concerns the signal side of the attack rather than the counters produced by incorrect candidates.

Selçuk formalised the statistical treatment of attack success, deriving expressions for success probability and advantage in both the linear and the differential setting [5]. That treatment explicitly assumes that incorrect candidates behave as independent random variables governed by the uniform parameter 2^−n^. Blondeau and Nyberg later clarified the relationship between differential and linear statistics [7], again retaining the randomisation assumption.

Research on GOST has concentrated on the full cipher: Isobe presented a single-key attack exploiting the self-similarity of the key schedule [8], and Dinur, Dunkelman, and Shamir subsequently strengthened such results [9]. Both address the 64-bit Russian national standard [10] and therefore rely on sampling rather than exhaustive enumeration.

The methodological precedent is provided by Cid, Murphy, and Robshaw, who constructed small-scale variants of the Advanced Encryption Standard (AES) so that properties intractable at full scale might be computed exactly [11]. Lipmaa and Moriai analysed the differential properties of addition modulo 2^n^ [12], a result pertinent here because the cipher examined combines modular addition with exclusive-or differences, which renders key-independent characteristics unreliable and motivates a per-key treatment.

In summary, the existing literature either adopts the randomisation hypothesis as a premise or investigates the signal side analytically; direct exhaustive measurement of the wrong-key counter distribution appears to be absent.

## III. Methods

### A. Cipher Under Study

Mini-GOST is a reduced-scale Feistel cipher modelled on GOST 28147-89 [10]. The block comprises 16 bits and the key 32 bits, divided into four bytes K~1~ to K~4~. Twelve rounds are applied, the round function being g(k, x) = ROTL8(PI((x + k) mod 256), 5), where PI denotes a byte substitution assembled from two four-bit tables and ROTL8 a cyclic left shift. The round transformation maps (L, R) to (R ⊕ g(k, L), L); the subkey order is K~1~ K~2~ K~3~ K~4~ K~1~ K~2~ K~3~ K~4~ K~4~ K~3~ K~2~ K~1~; and the halves are exchanged after the final round. The 16-bit block permits exhaustive enumeration of the codebook, which is the property motivating this choice.

### B. Decomposition and Differential Search

The cipher is decomposed as π = π″ ∘ π′, where π′ comprises the first ten rounds and π″ the remaining two rounds together with the final exchange; the map π″ depends only on K~1~ and K~2~. For a fixed key, the exact differential probability of the prefix is P(α, β) = 2^−16^ · |{x : π′(x) ⊕ π′(x ⊕ α) = β}|, and the pair (A, B) maximising it is determined by exhaustive search over all nonzero α and all β. This search costs 2^32^ operations per key and dominates the running time.

### C. Counter Construction

Canonical pairs (x, x ⊕ A) satisfying x < x ⊕ A are generated, of which exactly 2^15^ exist. A subset of M pairs is selected without replacement by a Fisher–Yates shuffle, which guarantees that no pair occurs twice in either order. For every candidate pair of final subkeys, the last two rounds are inverted and the recovered difference is compared with B. The resulting statistic is S(K′) = M^−1^ · |{pairs whose recovered difference equals B}|.

Two quantities are extracted. The signal S~true~ = S(K~1~, K~2~) satisfies S~true~ = P(A, B) identically when the full material is employed, which furnishes an exact consistency check. The noise floor S̄ is the mean of S(K′) over the 2^16^ − 1 incorrect candidates.

### D. Principal Measure

The principal measure is the mean of the per-key ratio, R = K^−1^ · Σ~k~ P(A, B)(k) / S̄(k), in which the ratio is formed separately for each key before averaging. This differs from the ratio of the two means, since by Jensen's inequality the expectation of a reciprocal exceeds the reciprocal of the expectation; both values are therefore reported.

Three volumes of material are evaluated on nested samples within a single differential search: M = ⌈1 / P(A, B)⌉, M = ⌈10 / P(A, B)⌉, and M = 2^15^.

### E. Validation and Scale

Correctness is established in three independent ways: inversion of the final two rounds under the true subkeys reproduces the ten-round prefix on all 65 536 blocks without discrepancy; the identity S~true~ = P(A, B) holds exactly; and a reimplementation in a second language reproduces the raw counters without deviation. The experiment covers 2^17^ = 131 072 distinct keys, generated with rejection of repetitions, at approximately 0.68 seconds per key.

## IV. Results

The mean noise floor obtained with the full material equals 2^−15.423^, as against the theoretical value of 2^−16^. The observed floor therefore exceeds the predicted value by a factor of 1.4915, with a 95% confidence interval of ±0.0032. The deviation is not confined to a small subset: 94.45% of keys exhibit a floor above the theoretical value, and the distribution possesses a pronounced upper tail, in which 2.21% of keys exceed three times that value and the maximum attains 12.25 times.

For the three volumes of material, R equals 31.14 ± 0.10, 26.46 ± 0.05, and 26.24 ± 0.05 respectively, whereas the corresponding ratios of means equal 24.74, 24.69, and 24.68. The constancy of the latter values is consistent with the theoretical expectation that the noise floor is independent of the quantity of material, since each per-candidate statistic is an unbiased estimator whose expectation does not depend on M. The elevated value for the smallest volume appears to be an artefact of estimator variance rather than a property of the cipher, consistent with the inequality noted in Section III-D. A quantity that does depend on the volume of material is the ratio of the signal to the largest rather than the mean wrong-key counter, which increases from 0.484 through 1.322 to 1.404 across the three volumes as the maximum concentrates.

An unanticipated structural phenomenon emerged during analysis. For approximately 1.92% of keys the optimal output difference B possesses a zero upper byte. The filtering condition then forces the two recovered left halves to coincide, the contribution of the second subkey cancels identically, and the counter becomes constant across all 256 values of that subkey, so that no information about K~2~ is conveyed. The noise floor for such keys is markedly higher, at 4.045 times the theoretical value, as against 1.441 for the remainder. All measures are therefore reported separately for the complete sample, the non-degenerate subset, and the degenerate subset.

The optimal differential probability averages 2^−10.798^ and ranges from 2^−11.830^ to 2^−8.524^. With the full material the correct subkey pair attains the highest counter for 94.16% of keys, which indicates that the distinguisher operates as intended. Taken together, the measurements suggest that the actual floor exceeds the theoretical one by approximately one half. Expressed as the mean per-key ratio defined in Section III-D, the separation between signal and noise falls from 36.8, the value implied by the theoretical floor, to the measured 26.2.

## V. Conclusion

This proposal has described an experimental investigation of the wrong-key randomisation hypothesis in differential cryptanalysis. Through a reduced-scale Feistel cipher whose 16-bit block permits complete enumeration, both the optimal differential probability and the full distribution of wrong-key counters can be computed exactly rather than estimated by sampling.

The evidence obtained thus far indicates that the noise floor assumed in standard analyses is systematically optimistic. Across 131 072 keys the measured floor exceeds 2^−16^ by a factor of approximately 1.49, reaching a factor of 12 for the least favourable keys. Since the security margin claimed for a differential attack depends upon the separation between signal and noise, an underestimated floor would appear to imply an overestimated margin. A secondary finding concerns a class of keys, approximately 1.92% of the sample, for which the attack is structurally incapable of recovering one of the two targeted subkeys.

Certain limitations should be acknowledged. The optimal differential is determined with knowledge of the key, which suits the measurement of a structural property but does not correspond to the situation of an adversary. The findings also pertain to a single reduced-scale construction, and their extension to ciphers of practical dimensions remains to be established.

Future work will proceed in three directions: an analytical explanation of the excess, conjectured to arise because an output difference selected for its high probability may retain an elevated probability under incorrect partial decryption; a comparison with the corresponding linear attack on the same cipher; and an examination of whether the effect persists in reduced-scale variants of other designs.

## References

[1] E. Biham and A. Shamir, "Differential cryptanalysis of DES-like cryptosystems," *J. Cryptol.*, vol. 4, no. 1, pp. 3–72, 1991.

[2] M. Matsui, "Linear cryptanalysis method for DES cipher," in *Proc. Adv. Cryptol. — EUROCRYPT*, 1993, pp. 386–397.

[3] X. Lai, J. L. Massey, and S. Murphy, "Markov ciphers and differential cryptanalysis," in *Proc. Adv. Cryptol. — EUROCRYPT*, 1991, pp. 17–38.

[4] K. Nyberg and L. R. Knudsen, "Provable security against a differential attack," *J. Cryptol.*, vol. 8, no. 1, pp. 27–37, 1995.

[5] A. A. Selçuk, "On probability of success in linear and differential cryptanalysis," *J. Cryptol.*, vol. 21, no. 1, pp. 131–147, 2008.

[6] J. Daemen and V. Rijmen, "Probability distributions of correlation and differentials in block ciphers," *J. Math. Cryptol.*, vol. 1, no. 3, pp. 221–242, 2007.

[7] C. Blondeau and K. Nyberg, "New links between differential and linear cryptanalysis," in *Proc. Adv. Cryptol. — EUROCRYPT*, 2013, pp. 388–404.

[8] T. Isobe, "A single-key attack on the full GOST block cipher," in *Proc. Fast Softw. Encryption (FSE)*, 2011, pp. 290–305.

[9] I. Dinur, O. Dunkelman, and A. Shamir, "Improved attacks on full GOST," in *Proc. Fast Softw. Encryption (FSE)*, 2012, pp. 9–28.

[10] *Cryptographic Protection for Data Processing Systems: Cryptographic Transformation Algorithm*, GOST Standard 28147-89, 1989.

[11] C. Cid, S. Murphy, and M. J. B. Robshaw, "Small scale variants of the AES," in *Proc. Fast Softw. Encryption (FSE)*, 2005, pp. 145–162.

[12] H. Lipmaa and S. Moriai, "Efficient algorithms for computing differential properties of addition," in *Proc. Fast Softw. Encryption (FSE)*, 2001, pp. 336–350.
