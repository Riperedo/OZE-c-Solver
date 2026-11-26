#!/bin/bash
# Example script: Repulsive Yukawa Potential (ID 6)

set -e

cd "$(dirname "$0")/.." || exit 1

if [ ! -f build/facdes_solver ]; then
    echo "Executable build/facdes_solver not found. Running make..."
    make
fi

echo "========================================="
echo " Example: Repulsive Yukawa Potential"
echo "========================================="
echo "Running solver with:"
echo "  - Closure:         HNC"
echo "  - Potential ID:    6 (Repulsive Yukawa)"
echo "  - Volume fraction: 0.2"
echo "  - Temperature T*:  1.0"
echo "  - Screening z:     1.8"
echo "  - Radial nodes:    2048"
echo "  - Fourier nodes:   512"
echo ""

./build/facdes_solver --closure HNC --potential 6 \
                      --volfactor 0.2 --temp 1.0 --lambda_a 1.8 \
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
