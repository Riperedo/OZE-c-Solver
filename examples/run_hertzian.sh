#!/bin/bash
# Example script: Hertzian Soft-Core Potential (n = 2.5, ID 13)

set -e

cd "$(dirname "$0")/.." || exit 1

if [ ! -f build/facdes_solver ]; then
    echo "Executable build/facdes_solver not found. Running make..."
    make
fi

echo "========================================="
echo " Example: Hertzian Potential (n = 2.5)"
echo "========================================="
echo "Running solver with:"
echo "  - Closure:         HNC"
echo "  - Potential ID:    13 (Hertzian)"
echo "  - Volume fraction: 0.3"
echo "  - Temperature T*:  1.0"
echo "  - Radial nodes:    2048"
echo "  - Fourier nodes:   512"
echo ""

./build/facdes_solver --closure HNC --potential 13 \
                      --volfactor 0.3 --temp 1.0 \
                      --nodes 2048 --knodes 512 \
                      --save-gamma --output-dir output

echo ""
echo "========================================="
echo " Generated files in output/:"
echo "========================================="
ls -lh output/HNC_*.dat 2>/dev/null || echo "No .dat files generated"
echo ""
echo "To visualize with Gnuplot:"
echo "  gnuplot -e 'plot \"output/HNC_GdeR.dat\" with lines title \"g(r)\"; pause -1'"
echo "  gnuplot -e 'plot \"output/HNC_SdeK.dat\" with lines title \"S(k)\"; pause -1'"
