import unittest

import numpy as np

from adafdr_rescue import (
    benjamini_hochberg,
    constant_shape_learner,
    crossfit_plus_one,
    crossfit_theorem,
    histogram_shape_learner,
    plus_one_mirror,
    select_mirror_scale,
    theorem_mirror,
)


class MirrorScaleTests(unittest.TestCase):
    def test_plus_one_selects_exact_breakpoint(self):
        p = np.array([0.01, 0.02, 0.03, 0.04, 0.95])
        result = plus_one_mirror(p, np.ones(p.size), level=0.5)
        # At gamma=.04: (1+0)/4=.25.  At gamma=.05 the upper-tail p=.95
        # enters, but (1+1)/4=.5 remains feasible, so the cap is selected.
        self.assertAlmostEqual(result.gamma, 0.5)
        np.testing.assert_array_equal(
            result.reject, np.array([True, True, True, True, False])
        )
        self.assertEqual(result.mirror_count, 1)
        self.assertEqual(result.estimated_fdp, 0.5)

    def test_plus_one_makes_no_sparse_discovery(self):
        result = plus_one_mirror([0.001, 0.8, 0.9], [1, 1, 1], level=0.1)
        self.assertEqual(result.discoveries, 0)
        self.assertEqual(result.gamma, 0.0)

    def test_threshold_cap_applies_to_every_hypothesis(self):
        result = select_mirror_scale(
            [0.001, 0.002, 0.003, 0.004],
            [1.0, 2.0, 4.0, 8.0],
            0.9,
            offset=1,
        )
        self.assertLessEqual(float(np.max(result.thresholds)), 0.5)

    def test_theorem_minimum_can_force_no_rejections(self):
        result = theorem_mirror(
            [0.001, 0.002, 0.9, 0.95],
            [1, 1, 1, 1],
            0.1,
            min_discoveries=3,
        )
        self.assertEqual(result.discoveries, 0)

    def test_raw_and_plus_one_are_distinct(self):
        p = [0.001, 0.8, 0.9]
        raw = select_mirror_scale(
            p, [1, 1, 1], 0.1, offset=0, min_discoveries=1
        )
        corrected = plus_one_mirror(p, [1, 1, 1], 0.1)
        self.assertEqual(raw.discoveries, 1)
        self.assertEqual(corrected.discoveries, 0)


class CrossfitTests(unittest.TestCase):
    def test_histogram_shape_is_positive_and_training_only(self):
        p = np.linspace(0.001, 0.999, 100)
        x_train = np.linspace(0, 1, 100)[:, None]
        x_test = np.array([[-1.0], [0.25], [2.0]])
        shape = histogram_shape_learner(p, x_train, x_test)
        self.assertEqual(shape.shape, (3,))
        self.assertTrue(np.all(np.isfinite(shape)))
        self.assertTrue(np.all(shape > 0))
        self.assertAlmostEqual(float(np.mean(shape)), 1.0)

    def test_crossfit_indices_partition_input(self):
        rng = np.random.default_rng(1)
        p = rng.uniform(size=101)
        x = rng.normal(size=(101, 2))
        result = crossfit_plus_one(
            p, x, 0.1, shape_learner=constant_shape_learner, random_state=7
        )
        indices = np.concatenate(result.fold_indices)
        np.testing.assert_array_equal(np.sort(indices), np.arange(p.size))
        self.assertEqual(result.reject.shape, p.shape)
        self.assertEqual(result.fold_results[0].level, 0.05)
        self.assertEqual(result.fold_results[1].level, 0.05)

    def test_theorem_uses_full_sample_for_c0_minimum(self):
        p = np.full(100, 0.9)
        p[:20] = 0.001
        x = np.arange(100)[:, None]
        result = crossfit_theorem(
            p,
            x,
            0.1,
            c0=0.1,
            shape_learner=constant_shape_learner,
            random_state=3,
        )
        self.assertEqual(result.fold_results[0].min_discoveries, 10)
        self.assertEqual(result.fold_results[1].min_discoveries, 10)

    def test_bh_known_example(self):
        rejected = benjamini_hochberg([0.001, 0.02, 0.2, 0.9], 0.1)
        np.testing.assert_array_equal(rejected, [True, True, False, False])


if __name__ == "__main__":
    unittest.main()
