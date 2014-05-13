#include "types.h"

// ---------------------------------------------------------------------------
// Find max Courant number across domain
// ---------------------------------------------------------------------------
__kernel void maxCourantNumber(const uint input_elements, __local float *scratch,
		__global const uint *iact, __global const float *H,
		__global const float *etu, __global const float *qxu,
		__global const float *qyu, __global float *courant)
{
	// Initialize max Courant number
	uint idx = get_global_id(0);
	float courant_max = 0.f;

	// Loop sequentially over chunks of input vector
	while (idx < input_elements) {
		if (iact[idx]) {
			const float dp = H[idx] + etu[idx];
			const float qx = qxu[idx];
			const float qy = qyu[idx];
			const float courant_tmp = sqrt(9.81f*dp) + sqrt(qx*qx + qy*qy) / dp;
			courant_max = (courant_tmp > courant_max ? courant_tmp : courant_max);
		}
		idx += get_global_size(0);
	}

	// Store result in local memory
	const uint local_idx = get_local_id(0);
	scratch[local_idx] = courant_max;
	barrier(CLK_LOCAL_MEM_FENCE);

	// Perform parallel reduction
	for (uint offset = get_local_size(0) / 2; offset > 0; offset /= 2) {
		if (local_idx < offset) {
			const float courant_tmp = scratch[local_idx + offset];
			courant_max = scratch[local_idx];
			scratch[local_idx] = (courant_tmp > courant_max ? courant_tmp : courant_max);
		}
		barrier(CLK_LOCAL_MEM_FENCE);
	}

	// Store result in global memory
	if (local_idx == 0) {
		courant[get_group_id(0)] = scratch[0];
	}
}


// ---------------------------------------------------------------------------
// Search for the neighbouring wet cell with highest water level
// ---------------------------------------------------------------------------
__kernel void wetting(__constant const Constants *constants,
		__global const uint *IWET, __global const uint *iact,
		__global float *etu)
{
	// Element index
	const uint num_cols = get_global_size(0);
	const uint idx = get_global_id(0) + get_global_id(1)*num_cols;

	// Ignore the first and last columns and rows
	if (IWET[idx] && !iact[idx]) {
		// No need to check idx_tmp is within array limits
		// assuming that IWET = 0 on domain edges
		float ttmp = etu[idx];
		uint indx;

		// Search for the neighbouring wet cell with highest water level
		uint idx_tmp = idx + 1;
		float etutmp = etu[idx_tmp];
		if (iact[idx_tmp] && etutmp > ttmp) {
			ttmp = etutmp;
			indx = idx_tmp;
		}

		idx_tmp = idx - 1;
		etutmp = etu[idx_tmp];
		if (etutmp > ttmp && iact[idx_tmp]) {
			ttmp = etutmp;
			indx = idx_tmp;
		}

		idx_tmp = idx + num_cols;
		etutmp = etu[idx_tmp];
		if (iact[idx_tmp] && etutmp > ttmp) {
			ttmp = etutmp;
			indx = idx_tmp;
		}

		idx_tmp = idx - num_cols;
		etutmp = etu[idx_tmp];
		if (etutmp > ttmp && iact[idx_tmp]) {
			ttmp = etutmp;
			indx = idx_tmp;
		}

		// Increase water level in current cell and decrease in neighbour
		etutmp = etu[idx];
		const float dp_min = constants->dpMin;
		if ((ttmp - etutmp) > (dp_min * 2.f)) {
			etu[idx] = etutmp + dp_min;
			etu[indx] = etu[indx] - dp_min;
		}
	}
}


__kernel void wetting2(__constant const Constants *constants,
		__global const uint *IWET, __global const uint *iact,
		__global float *etu)
{
	// Element index
	const uint num_cols = get_global_size(0);
	const uint idx = get_global_id(0) + get_global_id(1)*num_cols;

	// Search for the neighbouring wet cell with highest water level
	if (IWET[idx] && !iact[idx]) {
		__global float *et_tmp = &etu[idx];

		// No need to check idx_tmp is within array limits
		// assuming that IWET = 0 on domain edges
		uint idx_tmp = idx+1;
		if (iact[idx_tmp] && etu[idx_tmp] > *et_tmp) {
			et_tmp = &etu[idx_tmp];
		}

		idx_tmp = idx-1;
		if (iact[idx_tmp] && etu[idx_tmp] > *et_tmp) {
			et_tmp = &etu[idx_tmp];
		}

		idx_tmp = idx+num_cols;
		if (iact[idx_tmp] && etu[idx_tmp] > *et_tmp) {
			et_tmp = &etu[idx_tmp];
		}

		idx_tmp = idx-num_cols;
		if (iact[idx_tmp] && etu[idx_tmp] > *et_tmp) {
			et_tmp = &etu[idx_tmp];
		}

		// Increase water level in current cell and decrease in neighbour
		const float et = etu[idx];
		const float et_max = *et_tmp;
		const float dp_min = constants->dpMin;
		if ((et_max - et) > (dp_min * 2.f)) {
			etu[idx] = et + dp_min;
			*et_tmp = et_max - dp_min;
		}
	}
}
