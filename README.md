# PC-8649 verification

Read proof.md for the statement, conventions and limitations. Run the following with Python 3 and NumPy.

    sh verify.sh

check_output.txt contains reference output. The script checks the Legendre coefficients and positive quadratures at degrees 1–12, constructs 72 finite extremal skies, and directly computes their angular powers by pairwise dot products. It also verifies the directional inequality for 40 random nonnegative skies. No survey or private input is required.

Text and data under CC BY 4.0. Code under Apache-2.0.
