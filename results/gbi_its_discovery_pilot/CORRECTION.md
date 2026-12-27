### Correction to the June 2026 ITS discovery pilot

**Written December 2026, after the pilot was re-run.** This note corrects `results/gbi_its_discovery_pilot/` (D30 to D32). The original files are kept unchanged beside it, so the record stays readable.

#### What is wrong

**The fungal genus tables in this pilot are the host plant’s own ribosomal DNA.**

Both runs were re-done from the public reads with this repository’s own commands. Of the fungal calls that could be re-checked — 80 from *Streptanthus glandulosus* (SRR30183458) and 5 from *Silene verecunda* (SRR30183952) — **every one matches a complete plant ribosomal repeat at least as well as it matches any fungus**, and almost all of them lie inside the conserved 18S or 28S genes rather than in a spacer. One example: a 62-base feature reported as *Hyphopichia pseudorhagii* matches Brassicaceae 18S at 100 per cent identity over its whole length. (That identification came from a separate `blastn` against GenBank record PV700194, not from the screen. **The screen’s own plant reference deliberately contains no Brassicaceae**, so that it cannot depend on having the host’s family — and it still drops all 80.)

So the two genus tables, and the shared-background reasoning built on them, do not describe fungi. They should not be used or cited.

#### Why it happened

- `ITSx` was run with `--partial 50`. That setting accepts a partial 5.8S anchor and then labels everything before it `ITS1`. On a 150-base read of plant ribosomal DNA, conserved 18S is written into the ITS1 file. The region handed on was never a spacer.

- Those fragments were then searched against a **Fungi-only** reference. When every reference sequence is a fungus, the best match is always a fungus. Identity and coverage cut-offs do not change that, because the conserved ribosomal genes are similar enough across kingdoms to pass them.

- The sentence in D30 and in the pilot’s own report — that because ITSx removes the 5.8S, “plant ITS cannot spuriously match a fungal ITS” — is therefore wrong. The fragments in question were not ITS at all.

- D23 had already required a host plant ribosomal DNA filter before classification. It was never built. That gap is the direct cause.

#### What still holds

- **The *Alternaria* contrast stands.** *Alternaria* ribosomal DNA is present in the *Silene* run and absent from the *Streptanthus* run. This was confirmed independently in the assembled (Logan) contigs of the same runs, where a piece covering the whole ITS2 matches *Alternaria infectoria* at 99.1 per cent over 217 bases, with nothing comparable in *Streptanthus*. It is, however, a trace: in the *Silene* reads the fungus accounts for about 31 of every million reads in that run, which across all of its reads is roughly one twentieth of one copy of the fungus’s genome.

- **The baiting step reproduces.** Independent slices of both runs baited **2.53 and 0.262 per cent** of reads, against the published **2.52 and 0.261** — close, and not identical.

- **The targeted search reproduces**, returning the published RPB2 result exactly.

- Plant-only control data gave no fungal calls at shallow depth; the failure above appears at the depth and fragment lengths of real plant genome runs. **That zero is weak on its own** — nothing known-positive was run beside it, so it cannot separate “no fungus was there” from “nothing would have been found either way”.

#### Two smaller errors in the same report

- The row “reads (total) 220.0 M” for SRR30183458 is **spots, not reads**. The public record gives 219,969,757 spots and 65,990,927,100 bases, so 439.9 million reads. The *Silene* figure is likewise spots. **The percentages of reads baited are not affected by this**: they were computed against the true read count, not against this row. The re-run is what proves it — that near-agreement is itself the proof. On real reads the re-run gives 2.53 against the published 2.52. **Had the published share been computed on spots — half as many — then 2.52 per cent of 219,969,757 spots is 5,543,238 reads, which is 1.26 per cent of the 439,939,514 real reads: the re-run would have measured about half the published figure, not matched it.**

- `read_support` cannot be compared between data sets: the second dereplication ran without `--sizein`, so the read counts from the first were discarded and each feature restarted at one.

#### What is being changed

- **A host screen.** Every feature is searched against complete plant ribosomal repeat units (18S through 28S) and dropped when the plant scores at least as high as the fungus. Tested on the data above, it removes all 85 false calls and loses none of 455 features from known fungi.

- **A fungal check inside the 5.8S.** At positions 80 to 94 of the 5.8S, fungi read `ATTCAGTGAATCATC`. Flowering plants read `ATCCCGTGAACCATC` and gymnosperms `ATCCCGTGAATCATC`, three and two bases away. Counted over the whole UNITE all-eukaryote release 20.11.2026, three times by three sessions with the same answer: the exact spelling is in **80,908 of 113,201 fungal records**, in **709 of 9,003 animal records**, and in **1 of 38,368 green-plant records** — and that single record, *Hydnocarpus borneensis* MH680711, matches fungi far better than plants (455 letters at 88.6 per cent of *Ramulispora sorghi*, scoring 540 against 267 for its nearest plant), so it is a mislabelled fungus. **No real plant record spells it exactly.** Allowing one mismatch, 763 of 38,368 green-plant records reach it, very unevenly: 570 of 2,341 green algae, 101 of 690 liverworts, 39 of 1,717 mosses, but only 16 of 33,311 flowering plants. **The two sides are not treated alike, on purpose.** The plant spellings must match **exactly**; the fungal spelling is accepted **up to one letter off**. The reason is that the two readings carry different authority. **Reading “plant” drops the feature outright** (`classify_its_blast.py` marks it non-fungal), so it has to be certain. **Reading “fungal” decides nothing by itself** — the feature still has to pass the host screen and the placement gate — so a missed fungal reading costs only a note. The 763 figure above is the argument for the plant side being exact; it says nothing against a mismatch on the fungal side. **Real data is why the fungal side is not exact:** of 42 *Golovinomyces* reads found in a plant run, none carried the piece exactly. A second probe, `TGAAGAACGCAGCGA`, is read the same way. **It is also not even across fungi:** of complete ribosomal units tested it is in 51 of 60 Ascomycota and 52 of 60 Basidiomycota, 8 of 11 Mucoromycota, and **none of 7 chytrids or the 1 Zoopagomycota**. It separates fungi from plants, not fungi from everything, and it will not see a chytrid at all. **What it reads is the individual reads behind a feature that happen to span that spot** — not the fragment that would carry the name, which is the gate below’s business. In short it can reject on its own but never accept on its own.

- **Names only as far as the evidence reaches**: the lowest rank on which all *near-best* matches agree, with the highest-scoring among them required to agree as well, instead of copying the single best hit’s whole lineage. (This describes the repaired code. A December build carried a guard that let a name pass one rank deeper when the best record’s own entry at that rank was a placeholder such as `_fam_Incertae_sedis`; it is removed, and the behaviour is now tested in both directions.)

- **A gate on where the fragment sits.** A name is only taken from the spacers, ITS1 and ITS2. A fragment that aligns to the conserved 18S, 5.8S or 28S instead is refused whatever it matches, **which is the direct answer to the extraction fault above** — it is what stops conserved gene mislabelled as spacer from being named at all. **This judges where the nameable fragment sits**, which is a different question from the spelling the check above reads in the underlying reads — a feature can be refused a name here while its reads still carry a fungal spelling. (How often a conserved-gene fragment still slips through was last measured at an earlier commit and has not been measured since; that figure sits in the repository with the commit it belongs to, and nothing here rests on it.)

- Repairs to the extraction path, the search sensitivity, the read counts, and the handling of a sample that yields nothing.

#### How to repeat the check

Re-run the pilot’s own commands on a slice of each public run, then search the resulting features against complete plant ribosomal units with `blastn -task blastn` and compare bit scores with the UNITE result. The plant wins for all 85. The plant reference units used are listed in the repaired workflow. They include no Brassicaceae, so the 80 *Streptanthus* calls never depended on having that host’s family; they do include one unit from Caryophyllaceae (*Silene nutans*), and taking it out still drops all five *Silene* calls. The screen does not depend on having the host’s own sequence.

#### What this note got wrong about itself

Two of its own claims were corrected before publication, and they were wrong in different ways. **One rested on evidence too narrow to carry it.** **The other was simply mistaken about what the reference set contains.** Both are set down because each tells you how far to trust the claims above; **ordinary revision is not listed here, and there has been a great deal of it.** The first said *plants* read `ATCCCGTGAATCATC` and that the fungal spelling was in no plant or animal. **What was wrong there was the scope, not the spelling** — gymnosperms do read it that way, and the sentence above still says so; flowering plants do not: 55 of the 60 plants in that first test were gymnosperms, 50 of them one genus, and the claim did not survive a wider test. The second said the reference units held nothing from either host’s family, and one of them is a *Silene*.
