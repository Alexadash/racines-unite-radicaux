#include <iostream>
#include <gmp.h>
#include <mpfr.h>
#include <mpc.h>

int main() {
    mpc_t z;
    mpc_init2(z, 256); // 256 bits de précision (~77 chiffres décimaux)
    mpc_set_d_d(z, 1.0, 0.0, MPC_RNDNN);
    mpc_sqrt(z, z, MPC_RNDNN);
    mpc_out_str(stdout, 10, 30, z, MPC_RNDNN);
    std::cout << "\n";
    mpc_clear(z);
    return 0;
}