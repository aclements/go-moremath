// Copyright 2015 The Go Authors. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

package stats

import (
	"math"
	"testing"
)

func TestSampleQuantile(t *testing.T) {
	s := Sample{Xs: []float64{15, 20, 35, 40, 50}}
	testFunc(t, "Quantile", s.Quantile, map[float64]float64{
		-1:  15,
		0:   15,
		.05: 15,
		.30: 19.666666666666666,
		.40: 27,
		.95: 50,
		1:   50,
		2:   50,
	})
}

func TestMeanCI(t *testing.T) {
	var xs []float64
	naneq := func(a, b float64) bool {
		return a == b || (math.IsNaN(a) && math.IsNaN(b))
	}
	check := func(conf, wmean, wlo, whi float64) {
		t.Helper()
		mean, lo, hi := MeanCI(xs, conf)
		if !(naneq(mean, wmean) && naneq(lo, wlo) && naneq(hi, whi)) {
			t.Errorf("for %v, want %v@[%v,%v], got %v@[%v,%v]", xs, wmean, wlo, whi, mean, lo, hi)
		}
	}

	xs = []float64{-8, 2, 3, 4, 5, 6}
	check(0, 2, 2, 2)
	check(0.95, 2, -3.351092806089359, 7.351092806089359)
	check(0.99, 2, -6.39357495385287, 10.39357495385287)
	check(1, 2, -inf, inf)

	xs = []float64{1}
	check(0, 1, 1, 1)
	check(0.95, 1, -inf, inf)
	check(1, 1, -inf, inf)

	xs = nil
	check(0, math.NaN(), math.NaN(), math.NaN())
	check(0.95, math.NaN(), math.NaN(), math.NaN())
	check(1, math.NaN(), math.NaN(), math.NaN())
}

func TestSampleMeansWithZeroWeights(t *testing.T) {
	tests := []struct {
		name    string
		sample  Sample
		mean    float64
		geoMean float64
	}{
		{"leading zero", Sample{Xs: []float64{99, 1, 9}, Weights: []float64{0, 2, 2}}, 5, 3},
		{"zero-weight non-finite values", Sample{
			Xs:      []float64{1, math.NaN(), 9, math.Inf(1)},
			Weights: []float64{2, 0, 2, 0},
		}, 5, 3},
		{"zero-weight nonpositive value", Sample{Xs: []float64{4, 0}, Weights: []float64{1, 0}}, 4, 4},
		{"all zero weights", Sample{Xs: []float64{1, 9}, Weights: []float64{0, 0}}, math.NaN(), math.NaN()},
		{"no zero weights", Sample{Xs: []float64{1, 16}, Weights: []float64{3, 1}}, 4.75, 2},
	}
	check := func(t *testing.T, name string, got, want float64) {
		t.Helper()
		if !(math.IsNaN(got) && math.IsNaN(want)) && !(math.Abs(got-want) < 1e-14) {
			t.Errorf("%s() = %g, want %g", name, got, want)
		}
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			check(t, "Mean", tt.sample.Mean(), tt.mean)
			check(t, "GeoMean", tt.sample.GeoMean(), tt.geoMean)
		})
	}
}
