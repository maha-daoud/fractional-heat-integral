from pathlib import Path
import numpy as np
from radial_fem import solve


def main():
    root = Path(__file__).resolve().parent
    cpp = root / 'results_cpp'
    results = root / 'results'
    results.mkdir(exist_ok=True)
    orders = [0.2, 0.4, 0.6, 0.8, 1.0]
    times = np.arange(2001) * 0.0025
    cpp_r = np.loadtxt(cpp / 'radial_grid.csv', skiprows=1)
    lines = ['Python/C++ cross-validation (64 radial elements, 2001 time samples)',
             's | max transient difference | max stationary difference | difference in stationary relative mass-norm diagnostic']
    cpp_validation = np.loadtxt(cpp / 'validation.csv', delimiter=',', skiprows=1)
    for i, s in enumerate(orders):
        r, U, steady, exact, rel = solve(64, s, times)
        data = np.loadtxt(cpp / f'solution_s{s:.1f}.csv', delimiter=',', skiprows=1)
        stat = np.loadtxt(cpp / f'stationary_s{s:.1f}.csv', delimiter=',', skiprows=1)
        np.testing.assert_allclose(cpp_r, r, rtol=0, atol=1e-14)
        np.testing.assert_allclose(data[:, 0], times, rtol=0, atol=1e-13)
        np.testing.assert_allclose(stat[:, 0], r, rtol=0, atol=1e-14)
        np.testing.assert_allclose(stat[:, 2], exact, rtol=0, atol=1e-13)
        assert data[:, 1:].shape == U.shape
        err_time = np.max(np.abs(data[:, 1:] - U))
        err_steady = np.max(np.abs(stat[:, 1] - steady))
        err_rel = abs(cpp_validation[i, -1] - rel)
        assert max(err_time, err_steady, err_rel) < 1e-8
        lines.append(f'{s:.1f} | {err_time:.6e} | {err_steady:.6e} | {err_rel:.6e}')
    lines.append('All cross-language checks passed (absolute tolerance 1e-8).')
    report = '\n'.join(lines) + '\n'
    (results / 'cpp_python_validation.txt').write_text(report)
    print(report)


if __name__ == '__main__':
    main()
