from collections import defaultdict
import numpy as np
from scipy import sparse
from scipy import stats
from scipy.ndimage import gaussian_filter
from peakachu.utils import image_normalize, distance_normalize, calculate_expected
#from statsmodels.sandbox.stats.multicomp import multipletests

class Chromosome():
    def __init__(self, M, model, raw_M=None, weights=None,
        lower=6, upper=300, cname='chrm', res=10000, width=5):
        
        lower = max(lower, width+1)
        upper = min(upper, M.shape[0]-2*width)
        # calculate expected values
        if weights is None:
            self.exp_arr = calculate_expected(M, upper+2*width, raw=True)
            if M is raw_M:
                self.background = self.exp_arr
            else:
                self.background = calculate_expected(raw_M, upper+2*width, raw=True)
        else:
            self.exp_arr = calculate_expected(M, upper+2*width, raw=False)
            self.background = self.exp_arr
        
        self.raw_M = raw_M
        self.weights = weights

        # lower down the memory usage (use COO so explicit zeros never misalign with .data)
        M_coo = M.tocoo()
        R, C, data = M_coo.row, M_coo.col, M_coo.data
        validmask = np.isfinite(data) & (C - R > (-2 * width)) & (C - R < (upper + 2 * width))
        R, C, data = R[validmask], C[validmask], data[validmask]
        self.M = sparse.csr_matrix((data, (R, C)), shape=M.shape)
        self._band_offset = 2 * width
        self._band_width = upper + 4 * width
        self._band = np.zeros((M.shape[0], self._band_width), dtype=np.float64)
        if R.size > 0:
            self._band[R, C - R + self._band_offset] = data
        self.get_candidate(lower, upper)
        self.chromname = cname
        self.r = res
        self.w = width
        self.model = model
    
    def get_candidate(self, lower, upper):

        xs = []
        ys = []
        ps = []
        idx = np.arange(self.raw_M.shape[0])
        for i in range(lower, upper + 1):
            diag = self.raw_M.diagonal(i)
            e = self.background[i]
            if (diag.size > 0) and (e > 0):
                pos = diag > 0
                if not pos.any():
                    continue
                xi = idx[:-i][pos]
                yi = idx[i:][pos]
                d_pos = diag[pos]
                if self.weights is None:
                    exp = np.full(d_pos.size, e, dtype=float)
                else:
                    b1 = self.weights[:-i][pos]
                    b2 = self.weights[i:][pos]
                    exp = e / (b1 * b2)

                pvalues = stats.poisson(exp).sf(d_pos)
                finite = np.isfinite(pvalues)
                if finite.any():
                    xs.append(xi[finite])
                    ys.append(yi[finite])
                    ps.append(pvalues[finite])

        if xs:
            x_arr = np.concatenate(xs)
            y_arr = np.concatenate(ys)
            p_arr = np.concatenate(ps)
            mask = p_arr < 0.01
            self.ridx, self.cidx = x_arr[mask], y_arr[mask]
        else:
            self.ridx = np.empty(0, dtype=int)
            self.cidx = np.empty(0, dtype=int)

    def getwindow(self, coords):
        
        w = self.w
        coords = np.asarray(coords)
        if coords.size == 0:
            return np.empty((0, (2 * w + 1) ** 2), dtype=np.float64), np.empty((0, 2), dtype=int)
        xi, yi = coords[:, 0], coords[:, 1]
        mask = (xi - w >= 0) & (yi + w + 1 <= self.M.shape[0])
        xi, yi = xi[mask], yi[mask]
        if xi.size == 0:
            return np.empty((0, (2 * w + 1) ** 2), dtype=np.float64), np.empty((0, 2), dtype=int)
        seed = np.arange(-w, w + 1)
        delta = np.tile(seed, (seed.size, 1))
        xxx = xi.reshape((xi.size, 1, 1)) + delta.T
        yyy = yi.reshape((yi.size, 1, 1)) + delta
        # O(1) dense banded lookup (exact match to self.M for all offsets in (-2w, upper+2w))
        off = yyy - xxx + self._band_offset
        in_band = (off >= 0) & (off < self._band_width)
        if in_band.all():
            vvv = self._band[xxx, off]
        else:
            vvv = np.zeros(xxx.shape, dtype=np.float64)
            vvv[in_band] = self._band[xxx[in_band], off[in_band]]
        windows, clist = distance_normalize(vvv, self.exp_arr, xi, yi, w)
        if len(windows) == 0:
            return np.empty((0, (2 * w + 1) ** 2), dtype=np.float64), np.empty((0, 2), dtype=int)
        win_arr = np.asarray(windows, dtype=np.float64)
        smoothed = gaussian_filter(win_arr, sigma=(0, 1, 1), order=0)
        wmin = smoothed.min(axis=(1, 2), keepdims=True)
        wmax = smoothed.max(axis=(1, 2), keepdims=True)
        scaled = (smoothed - wmin) / (wmax - wmin)
        fea = scaled.reshape((scaled.shape[0], -1))
        clist = np.asarray(clist, dtype=int)

        return fea, clist

    def score(self, thre=0.5):

        print('scoring matrix {}'.format(self.chromname))
        print('number of candidates {}'.format(self.ridx.size))
        ri_parts = []
        ci_parts = []
        prob_parts = []
        # to lower down the memory usage
        batch_size = 100000
        n_cand = self.ridx.size
        for t in range(0, n_cand, batch_size):
            coords = np.column_stack((self.ridx[t:t + batch_size], self.cidx[t:t + batch_size]))
            fea, clist = self.getwindow(coords)
            if fea.shape[0] > 0:
                p = self.model.predict_proba(fea)[:, 1]
                pfilter = p > thre
                if pfilter.any():
                    ri_parts.append(clist[:, 0][pfilter])
                    ci_parts.append(clist[:, 1][pfilter])
                    prob_parts.append(p[pfilter])
        if ri_parts:
            ri = np.concatenate(ri_parts).astype(int)
            ci = np.concatenate(ci_parts).astype(int)
            prob_pool = np.concatenate(prob_parts)
        else:
            ri = np.empty(0, dtype=int)
            ci = np.empty(0, dtype=int)
            prob_pool = np.empty(0, dtype=float)
        
        result = sparse.csr_matrix((prob_pool, (ri, ci)), shape=self.M.shape)
        if ri.size > 0:
            data = self._band[ri, ci - ri + self._band_offset]
            self.M = sparse.csr_matrix((data, (ri, ci)), shape=self.M.shape)
        else:
            self.M = result

        return result, self.M

    def writeBed(self, outfil, prob_csr, raw_csr):
        
        prob_coo = prob_csr.tocoo()
        r = prob_coo.row
        c = prob_coo.col
        pvals = prob_coo.data
        raw_vals = np.asarray(raw_csr[r, c]).ravel() if r.size > 0 else np.empty(0)
        res = self.r
        cname = self.chromname
        with open(outfil, 'a') as out:
            lines = [
                f"{cname}\t{ri * res}\t{(ri + 1) * res}\t{cname}\t{ci * res}\t{(ci + 1) * res}\t{pv}\t{rv}\n"
                for ri, ci, pv, rv in zip(r, c, pvals, raw_vals)
            ]
            out.writelines(lines)
