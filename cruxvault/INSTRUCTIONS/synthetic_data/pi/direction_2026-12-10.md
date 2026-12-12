# PI direction, 2026-12-10 (verbatim from chat)

btw, our first objective is to make high quality synthetic data and after we have the high quality synthetic data only then we can train candi on it. so generating the high quality synthetic data is the first objective

then, we want to see how much synthetic data we should make? for which assays and celltypes? for which measurements? in other words, If we look back at peeling the onion, article, where I said that our new data set has 4 dimensions: cell type, assay, measurement, and genomic position. I'm not going to talk about the genomic position axis. Let's talk about the cell type, assay, and measurement. To train a good model, to train a good candy model, we need a data set that is rich in all 3 different axes. Cell type, assay, and measurement. Based on our current understanding of the EIC dataset, the measurement axis is very sparse and very imbalanced, and the train test split, which we cannot change, happen to be very imbalanced and not stratified well. So one potential use case for this synthetic data is to amend that imbalance between the train and test and that sparsity of different covariates in the training data and just add synthetic data to the training data to improve the data set. and make it a richer data that can teach Candy to better predict the blind data.

The point of starting from genome-wide average for creating synthetic data is that we cannot simulate cell type specific activities and patterns confidently. So our best and safest and most conservative way of creating synthetic data that does not introduce cell type specific false data into the model but at the same time follows biological average of the data set I think makes sense.

I believe that our goal here must be to create synthetic data that fill in the gaps of our current training data set. In measurement axis, assay axis, and cell type axis. Meaning that if we can make the training data more balanced and more enriched, with synthetic data, then we might have a better chance and a better shot at training a good Candy model.

As I said earlier, a very important part of this work is to make sure that the covariate effect that we are introducing into the data and the noise factor that we are introducing in the data are biologically accurate. Meaning that if we are introducing noise in the synthetic data, we are doing so in a biologically defensible way. Biologically and mathematically defensible way, and at the same time if we are introducing synthetic covariate effects those should be based on real known biological and experimental effects that we know exist.

So, a very non trivial and important and consequential part of this work is how to simulate covariate effects. For example, how to simulate an atac-seq Experiment that was done in lab X or has been done with sequence depth D or with read length L basically how should we modify the signal of the average to make it appear different ways in the synthetic data.

the "covariate effect introducing function" must be different for different covariates. some covariate changes must affect the signal so hugely that the synthetic data then fails one of the checks e.g. by changing the sequencing depth, the values change so heavily that cdf or other metrics might fail. in these cases, we must have a better and more versatile realism check (i.e. synthetic data quality control)

And especially since Candy is gonna be trained on these synthetic data these covariate effects introducing step must be biologically and empirically defensible and correct

I think this whole line of research is very important and very challenging and very complicated and it may take a long time ( /longrun /orchestrate ). So I want you to make sure that all of the important information including instructions, what has been done so far, goals and objectives, design decisions etc. are all stored in cruxvault/INSTRUCTIONS/synthetic_data and they survive session compaction.

## Earlier PI rulings in this line (from chat, 2026-12-10)

- "within the high level and abstract framework that i explained for how to generate the synthetic data, on the details, you are allowed to experiment, research, and optimize."
- On closing the synthetic-signal track if no repaired set beats version-4 realism: "no. you must iterate until we have a generator that can give us high quality synthetic data that pass the realism test."
- EIC-fair data only: never add external experiments, biosamples or donors (2026-12-08).
