from unittest import TestCase

from omicsflow.item_bindings import validate_pairs, validate_qc


class Evidence(TestCase):
    def test_pair_must_cover_distinct_samples_and_distances(self):
        row = dict(sample_a='a',sample_b='b',group_a='g1',group_b='g2',
                   same_group='False',pearson_vst='0.7',spearman_vst='0.8',
                   corr_distance='0.3',euclidean_distance='2')
        validate_pairs([row], ['a','b'])
        for rows in ([], [row,row], [dict(row,corr_distance='0.4')], [dict(row,same_group='True')]):
            with self.assertRaises(ValueError):
                validate_pairs(rows, ['a','b'])

    def test_filter_denominator_is_raw(self):
        rows = [dict(stage=stage,n_cells=str(count),retained_fraction=str(count/20))
                for stage,count in zip(['raw','after_qc_filter','after_doublet_filter'],[20,15,10])]
        validate_qc(rows, [20,15,10])
        rows[-1]['retained_fraction']=str(10/15)
        with self.assertRaises(ValueError):
            validate_qc(rows, [20,15,10])

    def test_summary_excludes_discarded_cells(self):
        from omicsflow.item_bindings import validate_retained
        cell = dict(cell='A', pass_qc='True', pass_doublet='True',
                    n_feature='100',n_count='240',pct_mt='2.25',pct_ribo='6.28')
        cells = [cell, dict(cell,cell='B',pass_qc='False'),dict(cell,cell='C',pass_doublet='False')]
        row = dict(n_cells='1',n_feature_median='100',n_feature_min='100',n_feature_max='100',
                   n_count_median='240',pct_mt_median='2.25',pct_ribo_median='6.28',
                   pass_qc_fraction='1',pass_doublet_fraction='1')
        validate_retained(cells,[row],[3,2,1])
        for bad in [dict(row,pass_qc_fraction='0.66667'),dict(row,n_feature_max='200')]:
            with self.assertRaises(ValueError):
                validate_retained(cells,[bad],[3,2,1])
