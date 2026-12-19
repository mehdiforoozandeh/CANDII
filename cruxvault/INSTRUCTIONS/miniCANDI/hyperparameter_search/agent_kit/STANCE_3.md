# Your stance: receptive field, masking and the training task

Search what the model sees and what it is asked. Keys of first interest: `conv_kernel`,
`n_levels` (the bottleneck resolution), `mask_prob_lo`, `mask_prob_hi`, `bin_mask_frac`,
`bin_mask_shape`, `bin_mask_span_bins`, `same_view_prob`, and the loss weights (`loss_w_impute`,
`loss_w_correct`, `loss_w_same`, `control_loss_weight`). The validation task is imputation: the
target track is fully hidden and the other assays of the cell type are visible.
