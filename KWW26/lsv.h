#pragma once

#include <concepts>
#include <algorithm>
#include <limits>
#include <vector>
#include <complex>
#include <cmath> // for pow, abs, log, ... for standard types
#include <type_traits>

// We need a version of eigen where the constant PI in kissFFT has
// been fixed and has full precision, like:
// git clone --depth 1 --branch 5.0.1 https://gitlab.com/libeigen/eigen.git eigen
#include <Eigen/Core>

// arbitrary precision and intervals
#include <boost/multiprecision/mpfr.hpp>
#include <boost/multiprecision/mpfi.hpp>
#include <boost/multiprecision/detail/default_ops.hpp>
#include <boost/multiprecision/eigen.hpp>

// arbitrary precision integers (for Bernoulli)
#include <boost/multiprecision/gmp.hpp>

//#include "clenshawcurtis.h"
#include "cheb.h"
#include "interval-root.h"
#include "verify.h"

// Range checking is disabled if NDEBUG or EIGEN_NO_DEBUG is defined

namespace lsv_ns {

namespace bmp = boost::multiprecision;

template <typename T, typename... TArgs>
concept type_one_of = (std::same_as<T, TArgs> || ...);

using std::max;
using std::pow;
using std::log;
using std::log1p;
using std::ceil;
using std::floor;
using std::exp;

using cheb_ns::Cheb;

template <int PREC = 64>
class LSV {
    public:
        // PREC is binary target precision;
        // DIGITS is decimal working precision,
        // we need it quite a bit higher than the target precision
        static constexpr int DIGITS = max(56, (11 * PREC) / 32); // FIXME
        using real_t     = bmp::number<bmp::mpfr_float_backend<DIGITS>>;
        using interval_t = bmp::number<bmp::mpfi_float_backend<DIGITS>>;

        static const interval_t e_;
        static const interval_t pi_;
        static const real_t real_eps_;
        static const real_t real_eps_sqrt_;

        template <typename var_t>
            using Vector2 = Eigen::Matrix<var_t,2,1>;
        template <typename var_t>
            using VectorX = Eigen::Matrix<var_t,Eigen::Dynamic,1>;
        template <typename var_t>
            using MatrixX = Eigen::Matrix<var_t,Eigen::Dynamic,Eigen::Dynamic>;

        using VectorXr  = VectorX<real_t>;
        using Vector2r  = Vector2<real_t>;
        using Vector2i  = Vector2<interval_t>;
        using VectorXi  = VectorX<interval_t>;

        using MatrixXr  = MatrixX<real_t>;
        using MatrixXi  = MatrixX<interval_t>;

        using complex_t = std::complex<real_t>;
        using complex_interval_t = std::complex<interval_t>;

        using Vector2c  = Vector2<complex_t>;
        using Vector2ci = Vector2<complex_interval_t>;
        using VectorXci = VectorX<complex_interval_t>;

        using MatrixXci = MatrixX<complex_interval_t>;

        using interval_cheb_t = Cheb<interval_t>;

        // various constants associated with the Abel function
        // \tA = \tilde{A} and \hA = \hat{A},
        // \tA_n(t) = a_{-1} t + a_\ell \log t + a_0 + a_1 / t + ... + a_n / t^n
        struct abel_meta_t {
            // n
            int n;
            // array of coefficients
            VectorXi coef;
            VectorXr coef_ni;
            // |\tA(t) - \tA_n(t)| \leq C0 |t|^{-n}  when  Re(t) \geq r
            interval_t r, C0;
            // \tA(t) is computed with desired accuracy when Re(t) \geq r_good
            interval_t r_good;
            // |\tA'(t) - a_{-1}| \leq C1 when Re(t) \geq r1,
            // with C1 significantly smaller than a_{-1}
            interval_t r1, C1, am1_minus_C1;
            // |z^3 \hA''(z) - 2 a_{-1}| \leq C2
            interval_t C2;
            // a complex interval containing the derivative of \tA^{-1}
            // on \tA(\tP_1)
            complex_interval_t tA_inv_prime_c;

            // CONSTANTS FOR Euler-Maclaurin
            // nu, a parameter for radius of circles
            interval_t nu;
            // \leq (a_{-1} - C_1) / (a_{-1} + C_1)
            interval_t varkappa0;
            // \leq varkappa0
            interval_t varkappa1;
            // max of \kappa(w) / \kappa(w + s \zeta),
            // as used in the bound on C_\psi
            interval_t max_kappa_ratio;
            // lower bound on the distance from the preimage of the petal (\cP_1)^{1 / \gamma} under
            // the second branch to the boundary of ellipse A
            interval_t dist_P1_to_A;

            int Nstar;
            // Nstar-preimage of 1
            interval_t x_Nstar;

            int L, M, halfM;
        };

        // error and metadata for the invariant density
        struct h_meta_t {
            interval_cheb_t h;
            interval_t err, rho_A;
        };

    protected:
        interval_t gamma_,
                   gamma_inv_;

        MatrixXi abel_matrix(int n) const;
        void compute_ellipses();
        abel_meta_t compute_abel_stuff(int n, bool rough = false) const;

        static constexpr int PREC_ = PREC;
        int NEED_DIGITS_;
        int N_;

        abel_meta_t abel_, abel_rough_;

        // angle of sector S_C
        interval_t theta_C_;
        // parameters \rho of the ellipses
        interval_t rho_A_, rho_C_, rho_A_plus_, rho_C_plus_;
        // points, sum at which bounds the transfer operator norm
        interval_t norm_point_A_, norm_point_C_, norm_point_C_plus_;

        VectorXci derivatives_s_,
                  derivatives_c_;

        // common part of error in evaluation of sums for
        // first N_ basis Chebyshev polynomials
        VectorXi cheb_sum_small_const_error_;
        void compute_sum_small_const_error();

        void compute_derivatives_cs() {
            // check that required constants are set
            verify(abel_.halfM > 0 && abel_.M > 0
                    && abel_.Nstar > 0 && abel_.L > 0);

            VectorXci &s = derivatives_s_;
            VectorXci &c = derivatives_c_;

            s.resize(abel_.halfM);
            c.resize(abel_.halfM);

            interval_t tau = abel_.varkappa1 * abel_.nu / e_;

            const VectorXi B2 = bernoulli2k(abel_.L);    // B2(ell) = B_{2 ell}

#pragma omp parallel for
            for (int m = 1; m <= abel_.halfM; m++) {
                interval_t q = 2 * pi_ * (2 * m - 1) / interval_t(2 * abel_.M);
                complex_interval_t qq (0, q);
                s(m - 1) = tau * exp(qq);
                c(m - 1) = 0;
                for (int ell = 1; ell <= abel_.L; ell++) {
                    interval_t w = - q * (2 * ell - 1);
                    complex_interval_t ww (0, w);
                    interval_t www = B2(ell) * pow(tau, -(2*ell - 1)) / (2 * ell);
                    c(m - 1) += www * exp(ww);
                }
            }
            return;
        }

    public:
        LSV() {
            // an empty constructor, nothing initialized,
            // run set_gamma first...
        }
        LSV(const interval_t &gamma) {
            set_gamma(gamma);
        }

        const interval_t ONE = 1, HALF = ONE / 2;
        interval_t LOWER(const interval_t &x) const { return bmp::lower(x); }
        interval_t UPPER(const interval_t &x) const { return bmp::upper(x); }

        void set_gamma(const interval_t &gamma) {
            std::cout << "Setting gamma_, computing Abel function coeffs and constants..."
                << std::flush;

            gamma_ = gamma;

            gamma_inv_ = 1 / gamma_;

            compute_ellipses();

            interval_t mlogeps = log(interval_t(2)) * PREC_;

            N_ = int(ceil(bmp::upper(interval_t(
                        mlogeps / log(rho_C_ / rho_A_)
                        ))));

            {   // NEED_DIGITS_ (approximately)
                NEED_DIGITS_ = 1 + PREC / 3;
                // when computing the norm of the transfer operator matrix, we want for j < N:
                //   min(\rho_{C_+}^{-j} \rho_C^j, 10^{-DIGITS} \rho_C^j) < 0.001
                interval_t J = bmp::upper(interval_t(
                            13 / log (rho_C_plus_ / rho_C_)
                            ));
                if (J > N_) J = N_;
                NEED_DIGITS_ = max(NEED_DIGITS_, int(ceil(bmp::upper(interval_t(
                            (13 + J * log(rho_C_)) / log(real_t(10))
                            )))));
            }
            if(DIGITS < NEED_DIGITS_) {
                std::cout << "Need more DIGITS: " << NEED_DIGITS_ << "\n";
                verify(!(DIGITS < NEED_DIGITS_));
            }

            int n = int(ceil(bmp::upper(mlogeps))); // TODO what is the best choice?
            abel_ = compute_abel_stuff(n);
            abel_rough_ = compute_abel_stuff(8, true);  // 八八八八八八八八

            compute_derivatives_cs();
            compute_sum_small_const_error();

            interval_t CA_ratio = rho_C_ / rho_A_;
            std::cout
                << " done\n"
                << "  gamma_: " << gamma_
                << ", width: " << bmp::width(gamma_) << "\n"
                << "  PREC_: " << PREC_
                << ", DIGITS: " << DIGITS
                << ",  NEED_DIGITS_: " << NEED_DIGITS_ << "\n"
                << "  N_: " << N_ << "\n"
                << "  theta_C_: " << theta_C_
                << ", rho_A_: " << rho_A_ << ", rho_C_: " << rho_C_ << "\n"
                << "  rho_A_plus_: " << rho_A_plus_
                << ", rho_C_plus_: " << rho_C_plus_ << "\n"
                << ", rho_C_ / rho_A_: " << bmp::lower(CA_ratio) << "\n"
                << "  norm_point_A_: " << norm_point_A_
                << ", norm_point_C_: " << norm_point_C_ << "\n"
                << "  abel_:\n"
                << "    .coef_ni: " << abel_.coef_ni(0)
                << ", " << abel_.coef_ni(1) << ", " << abel_.coef_ni(2)
                << ", " << abel_.coef_ni(3) << ", " << abel_.coef_ni(4)
                << ", ...\n"
                << "    .n: " << abel_.n << "\n"
                << "    .r: " << abel_.r
                << ", .C0: " << abel_.C0
                << ", .r_good: " << abel_.r_good << "\n"
                << "    .r1: " << abel_.r1
                << ", .C1: " << abel_.C1
                << ", .C2: " << abel_.C2 << "\n"
                << "    .tA_inv_prime_c: " << abel_.tA_inv_prime_c << "\n"
                << "    .varkappa0: " << abel_.varkappa0
                << ", .varkappa1: " << abel_.varkappa1 << "\n"
                << "    .am1_minus_C1: " << abel_.am1_minus_C1
                << ", .dist_P1_to_A: " << abel_.dist_P1_to_A << "\n"
                << "    .L: " << abel_.L << ", .M: " << abel_.M << "\n"
                << "    .nu: " << abel_.nu
                << ", .Nstar: " << abel_.Nstar
                << ", .x_Nstar: " << abel_.x_Nstar << "\n"
                << "  abel_rough_:\n"
                << "    .coef_ni: " << abel_rough_.coef_ni(0)
                << ", " << abel_rough_.coef_ni(1) << ", " << abel_rough_.coef_ni(2)
                << ", " << abel_rough_.coef_ni(3)
                << ", ...\n"
                << "    .n: " << abel_rough_.n << "\n"
                << "    .r: " << abel_rough_.r
                << ", .C0: " << abel_rough_.C0
                << ", .r_good: " << abel_rough_.r_good << "\n"
                << "    .r1: " << abel_rough_.r1
                << ", .C1: " << abel_rough_.C1
                << ", .C2: " << abel_rough_.C2 << "\n"
                << "    .varkappa0: " << abel_.varkappa0
                << ", .varkappa1: " << abel_.varkappa1 << "\n"
                << "    .am1_minus_C1: " << abel_rough_.am1_minus_C1
                << ", .dist_P1_to_A: " << abel_rough_.dist_P1_to_A << "\n\n";

            return;
        }

        int NCheb() const { return N_; };
        int prec() const { return PREC_; };
        int KAbel() const { return abel_.n + 1; };
        int abel_n() const { return abel_.n; };
        interval_t alpha() const { return gamma_inv_; };
        interval_t gamma() const { return gamma_; };
        VectorXi abel_coef() const { return abel_.coef; };

        abel_meta_t abel_meta() { return abel_; };
        abel_meta_t abel_rough_meta() { return abel_rough_; };

        // branches
        Vector2i left(const interval_t &x) const {
            interval_t t = pow(2 * x, gamma_);
            return Vector2i(x * (1 + t), 1 + (gamma_ + 1) * t);
        }
        Vector2i right(const interval_t &x) const {
            return Vector2i(2 * x - 1, 2);
        }

        // inverses
        Vector2i left_inv(const interval_t &x) const {
            verify(bmp::lower(x) >= 0 && bmp::upper(x) <= 1);
            // max derivative is
            interval_t md = left(HALF)(1);
            // an interval enclosing the root
            interval_t guess(
                    bmp::lower(interval_t(x / md)),
                    bmp::upper(x) < HALF ? bmp::upper(x) : HALF
                    );

            auto f = [this, &x] (const interval_t &z) {
                Vector2<interval_t> r = left(z);
                r(0) -= x;
                return r;
            };
            return interval_root_ns::interval_newton(f, guess);
        }

        template <typename var_t> requires type_one_of<var_t, interval_t, complex_interval_t>
        Vector2<var_t> right_inv(const var_t &x) const {
            return Vector2<var_t>(
                    (x + var_t(1)) / var_t(2),
                    var_t(1) / var_t(2)
                    );
        }

        // sum S(x) = \sum_{k \geq 0} \varphi((x_k + 1) / 2) / J_k(x_k)
        // where \varphi is the vector of first N_ Chebyshev basis polynomials
        VectorXi cheb_sum(const interval_t &x) const {
            VectorXi r = VectorXi::Zero(N_);

            const interval_cheb_t cheb(0, 1, 1);

            // values of first N Chebyshev polynomials on [0,1]
            auto phi = [this, &cheb]<typename var_t>(const var_t &x) {
                // slow trigonometric evaluation is more precise
                // in interval arithmetic
                return cheb.basis_values_trig(x, N_);
            };
            auto phi_small = [this, &cheb]<typename var_t>(const var_t &x) {
                return cheb.basis_values_a(x, N_);
            };

            // for a **small** real x, return a rigorous approximation of S(z) = S(x^\gamma)
            // for the vector-valued observable of first N Chebyshev polynomials
            auto S_small = [this, &cheb, &phi_small](const interval_t &x) -> VectorXi {
                //interval_t z = pow(x, gamma_);
                VectorXi r = VectorXi::Zero(N_);
                Vector2i Ax = this->abel(x);

                {   // integral
                    VectorXi bi = cheb.beta_integral_a(0, x, N_);
                    r -= Ax(1) * bi;
                }

                // \varphi(z) / 2
                r += phi_small(x) / 2;

                {   // derivatives
                    const VectorXci &s = derivatives_s_;
                    const VectorXci &c = derivatives_c_;

                    VectorXi der = VectorXi::Zero(N_);
                    for (int m = 1; m <= abel_.halfM; m++) {
//std::cout << __LINE__
//    << " x: " << x << ", width: " << bmp::width(x)
//    << " Ax(0): " << Ax(0) << ", width: " << bmp::width(Ax(0))
//    << "\n";
                        Vector2ci xm_inv = abel_inv(Ax(0) + s(m-1));
                        der += ((c(m-1) * xm_inv(1)) * phi_small(xm_inv(0))).real();
                    }

                    der *= - 2 * Ax(1) / abel_.M;
                    r += der;
                }

                r += abel_.max_kappa_ratio * cheb_sum_small_const_error_;

                return r;
            };

            interval_t xk = x,
                       inv_Jk = 1;

            // add branches naively up to Nstar
            while (bmp::upper(xk) > abel_.x_Nstar) {
                r += phi(xk) * inv_Jk;
                Vector2i y = left_inv(xk);
                xk = y(0);
                inv_Jk *= y(1);
            }

            // add the rest when xk is small
            r += S_small(xk) * inv_Jk;
            return r;
        }

        // compute S(x) = \sum_{k \geq 0} (k + 1) \varphi(x_k) / J_k(x)
        // where \varphi is the vector of first N_ Chebyshev basis polynomials on [0,1],
        // only for gamma_ < 1
        VectorXi tau_sum(const interval_t &x) const {
            verify(gamma_ < 1);

            VectorXi r = VectorXi::Zero(N_);

            const interval_cheb_t cheb(0, 1, 1);

            // values of first N Chebyshev polynomials
            auto phi = [this, &cheb]<typename var_t>(const var_t &x) {
                return cheb.basis_values_trig(x, N_);
            };
            auto phi_small = [this, &cheb]<typename var_t>(const var_t &x) {
                return cheb.basis_values_a(x, N_);
            };

            // for a **small** real x, and K \geq 0, approximate \sum_{k \ge 0} \psi(k)
            // where \psi(k) = (k + K) \varphi(x_k) / J_k(x)
            auto S_small = [this, &cheb, &phi_small](const interval_t &x, int K) -> VectorXi {
                VectorXi r = VectorXi::Zero(N_);
                Vector2i Ax = this->abel(x);

                // \gamma a_\ell \int_0^x \log(u) \varphi(u) du
                VectorXi Ilog = - gamma_ * abel_.coef(1) * cheb.log_integral_a(x, N_);

                // \sum_{j=-1}^{n} a_j \int_0^x u^{\gamma j} \varphi(u) du
                // + \int_0^x (-A(x) + K) \varphi(u) du
                VectorXi Ipow = VectorXi::Zero(N_);
                for (int j = -1; j <= abel_.n; j++) {
                    interval_t c = (j == -1) ? abel_.coef(0) : abel_.coef(2 + j);
                    if (j == 0) {
                        c += -Ax(0) + K;
                    }
                    Ipow += c * cheb.beta_integral_a(j * gamma_, x, N_);
                }

                // I = - A'(x) \int_0^x (A(u) - A(x) + K) \varphi(u) du
                VectorXi I = -Ax(1) * (Ilog + Ipow);

                // integral term error
                interval_t Ierr = abs(Ax(1)) * abel_.C0
                    * pow(x, abel_.n * gamma_ + 1) / (abel_.n * gamma_ + 1);
                Ierr = interval_t(-1, 1) * bmp::upper(Ierr);
                for (int j = 0; j < N_; j++) {
                    I(j) += Ierr;
                }

                r += I;

                // boundary term
                r += K * phi_small(x) / 2;

                // derivatives
                const VectorXci &s = derivatives_s_, &c = derivatives_c_;

                VectorXi der = VectorXi::Zero(N_);
                for (int m = 1; m <= abel_.halfM; m++) {
                    Vector2ci aws = abel_inv(Ax(0) + s(m-1));
                    der += ((c(m-1) * aws(1) * (s(m-1) + complex_interval_t(K))) * phi_small(aws(0))).real();
                }
                der *= - Ax(1) / abel_.halfM;
                r += der;

                // EM error
                VectorXi EE(N_);
                {
                    const interval_t
                        &vk0 = abel_.varkappa0,
                        &vk1 = abel_.varkappa1,
                        &nu  = abel_.nu,
                        &am1 = abel_.coef(0),
                        &C1  = abel_.C1;
                    interval_t t = pow(x, -gamma_),
                               Bi = (am1 - C1) / (vk0 - vk1),
                               C = nu * vk1 / (am1 - C1);
                    verify(bmp::lower(t) > bmp::upper(C));

                    interval_t F = (am1 + C1) / (am1 - C1) * pow(t, 1 + gamma_inv_)
                        * ((1 + vk1) * Bi + (K + vk1 * nu) / (t - C)) * pow(t - C, -gamma_inv_);
                    F = bmp::upper(F);
                    EE = F * cheb_sum_small_const_error_;
                }

                r += EE;

                return r;
            };

            interval_t xk = x;
            interval_t inv_Jk = 1;
            int K = 1;

            // add branches naively up to Nstar
            while (bmp::upper(xk) > abel_.x_Nstar) {
                r += (K * inv_Jk) * phi(xk);
                Vector2i y = left_inv(xk);
                xk = y(0);
                inv_Jk *= y(1);
                K++;
            }

            // add the rest when xk is small using Euler-Maclaurin
            r += S_small(xk, K) * inv_Jk;
            return r;
        } // tau_sum

        // compute S(x) = \sum_{k \geq 0} \varphi(x_k) \log(J_k) / J_k(x)
        // where \varphi is the vector of first N_ Chebyshev basis polynomials on [0,1]
        VectorXi lambda_sum(const interval_t &x) const {

            VectorXi r = VectorXi::Zero(N_);

            const interval_cheb_t cheb(0, 1, 1);

            // values of first N Chebyshev polynomials
            auto phi = [this, &cheb]<typename var_t>(const var_t &x) {
                return cheb.basis_values_trig(x, N_);
            };
            auto phi_small = [this, &cheb]<typename var_t>(const var_t &x) {
                return cheb.basis_values_a(x, N_);
            };

            // for a **small** real x, and K \geq 0, approximate \sum_{k \ge 0} \psi(k)
            // where \psi(k) = \varphi(x_k) (K + \log J_k(x)) / J_k(x)
            auto S_small = [this, &cheb, &phi_small](const interval_t &x, interval_t K) -> VectorXi {
                interval_t t = pow(x, -gamma_);
                VectorXi r = VectorXi::Zero(N_);
                Vector2i Ax = this->abel(x);

                // integral
                VectorXi I = VectorXi::Zero(N_);

                // two simpler, exact integrals
                I += (log(- Ax(1) / gamma_) - K) * cheb.beta_integral_a(0, x, N_);
                I += (gamma_ + 1) * cheb.log_integral_a(x, N_);

                // log poly integral
                {
                    VectorXi aaa(abel_.n + 2);
                    aaa(0) = abel_.coef(0);
                    aaa(1) = abel_.coef(1); // a_\ell = -abel_.coef(1)
                    for (int k = 1; k <= abel_.n; k++) {
                        aaa(k + 1) = - k * abel_.coef(k + 2);
                    }
                    // TODO: check that we get good accuracy here
                    MatrixXi log_poly_int = cheb.log_poly_integral_a(x, gamma_, N_, aaa, abel_.n);
                    for (int k = 0; k < N_; k++) {
                        I(k) -= log_poly_int(k, 0) + interval_t(-1, 1) * bmp::upper(log_poly_int(k, 1));
                    }
                }

                {   // integral error
                    interval_t E = - x * log1p(
                            - abel_.C0 * pow(t - 1, - abel_.n) / abel_.am1_minus_C1
                            );
                    verify(E > 0);
                    for (int k = 0; k < N_; k++) {
                        I(k) += interval_t(-1, 1) * bmp::upper(E);
                    }
                }

                I *= Ax(1);

                r += I;

                // boundary term
                r += K * phi_small(x) / 2;

                // derivatives
                const VectorXci &s = derivatives_s_, &c = derivatives_c_;

                VectorXi der = VectorXi::Zero(N_);
                for (int m = 1; m <= abel_.halfM; m++) {
                    Vector2ci aws = abel_inv(Ax(0) + s(m-1));
                    complex_interval_t kappa_inverse_ratio = Ax(1) * aws(1);
                    der += (
                            c(m-1)
                            * (- log(kappa_inverse_ratio) + complex_interval_t(K)) * kappa_inverse_ratio
                            * phi_small(aws(0))
                           ).real();
                }
                der /= -abel_.halfM;
                r += der;

                // EM error
                VectorXi EE(N_);
                {
                    const interval_t
                        &vk1 = abel_.varkappa1,
                        &nu  = abel_.nu,
                        &am1 = abel_.coef(0),
                        &C1  = abel_.C1;

                    interval_t C = nu * vk1 / (am1 - C1);

                    verify(bmp::lower(t) > bmp::upper(C));

                    interval_t Theta = asin(C1 / am1) + (1 + gamma_inv_) * pi_ / 2,
                               M = (am1 + C1) / (am1 - C1) * pow(t / (t - C), 1 + gamma_inv_);

                    interval_t F = M * (K + sqrt(pow(log(M), 2) + pow(Theta, 2)));
                    F = bmp::upper(F);
                    EE = F * cheb_sum_small_const_error_;
                }

                r += EE;

                return r;
            };

            interval_t xk = x;
            interval_t inv_Jk = 1;

            // add branches naively up to Nstar
            while (bmp::upper(xk) > abel_.x_Nstar) {
                r -= log(inv_Jk) * inv_Jk * phi(xk);
                Vector2i y = left_inv(xk);
                xk = y(0);
                inv_Jk *= y(1);
            }

            // add the rest when xk is small using Euler-Maclaurin
            r += S_small(xk, -log(inv_Jk)) * inv_Jk;
            return r;
        }

        // Transfer operator for the induced map, the clever one.
        // This returns an approximation of the induced transfer operator by an
        // N_ by N_ matrix acting on the Chebyshev coefficients.
        MatrixXi Lind() const {
            const interval_cheb_t cheb(interval_t(1) / 2, 1, N_);
            const VectorXi x_nodes = cheb.nodes();

            // Compute (L T_n)(x) for n=0,...,N-1 and x in the node points
            MatrixXi L_values(N_, N_);
#pragma omp parallel for
            for (int ix = 0; ix < x_nodes.size(); ix++) {
                interval_t x = x_nodes(ix);
                L_values.col(ix) = cheb_sum(x) / interval_t(2);
            }

            // Approximate the result with Chebyshev polynomials
            MatrixXi R(N_, N_);
            {
                interval_cheb_t c(HALF, 1, N_);
                for (int k = 0; k < N_; k++) {
                    c.set_from_values(L_values.row(k).transpose());
                    VectorXi cc = c.coef();
                    R.col(k) = cc;
                }
            }
            {   // intersect the elements of R with their theoretical bounds
                interval_t norm_plus = cheb_sum(norm_point_C_plus_)(0),
                           C2N = pow(rho_C_plus_, - 2 * N_),
                           norm_plus_C2N = norm_plus / (1 - C2N);
                norm_plus_C2N = bmp::upper(norm_plus_C2N);
                VectorXi Cj(N_), Bbk(N_);
                for (int k = 0; k < N_; k++) {
                    Cj(k) = pow(rho_C_plus_, k);
                    Bbk(k) = (pow(rho_A_plus_, k) + pow(rho_A_plus_, -k))
                            * norm_plus_C2N;
                    Bbk(k) = bmp::upper(Bbk(k));
                }

                for (int k = 0; k < N_; k++) {
                    for (int j = 0; j < N_; j++) {
                        interval_t w = Bbk(k) * (1 / Cj(j) + Cj(j) * C2N),
                                   ww = interval_t(-1, 1) * bmp::upper(w);
                        R(j, k) = bmp::intersect(R(j, k), ww);
                        verify(bmp::width(R(j,k)) >= 0);
                    }
                }
            }

            return R;
        }

        h_meta_t h_meta() const {
            return h_meta(Lind());
        }

        static MatrixXi approx_inverse(const MatrixXi &M) {
            verify(M.rows() == M.cols());

            int n = M.rows();

            using lo = double;
            using MatrixXlo = Eigen::Matrix<lo, Eigen::Dynamic, Eigen::Dynamic>;
            MatrixXlo Ml(n, n);
            for (int i = 0; i < n; ++i) {
                for (int j = 0; j < n; ++j) {
                    Ml(i, j) = lo(bmp::median(M(i, j)));
                }
            }
            MatrixXlo Mli = Ml.inverse();
            MatrixXi R(n, n);
            for (int i = 0; i < n; ++i) {
                for (int j = 0; j < n; ++j) {
                    R(i, j) = Mli(i, j);
                }
            }
            return R;
        }

        h_meta_t h_meta(const MatrixXi &L) const {
            h_meta_t meta;

            interval_t a(interval_t(1) / 2),
                       b(1);
            int N = L.cols();

            // Cheb class for misc calculations
            interval_cheb_t cheb(a, b, 1);

            // iota is a vector of values of integrals on [1/2,1] of the basis
            // Chebyshev polynomials
            VectorXi iota = cheb.beta_integral_trig(0, b, N);

            VectorXi u = VectorXi::Zero(N);
            u(0) = 1 / iota(0);

            // Now the invariant density in Chebyshev basis
            // is h = (I - L + u iota)^{-1} u
            MatrixXi S = MatrixXi::Identity(N,N) - L + u * iota.transpose();
            VectorXi hv = interval_root_ns::linear_krawczyk(S, u);

            // h as a function
            meta.h = interval_cheb_t(hv, a, b);

            // *** Now h and L are computed

            // norm of an operator given by a matrix, a rough estimate,
            // corresponding to Lemma \ref{lem:mnorm}
            auto norm_Q = [] (const MatrixXi& Q, interval_t rho_A, interval_t rho_C) {
                verify(Q.cols() == Q.rows());
                int n = Q.cols();

                // do everything in low precision
                const int ROUGH_DIGITS = 15;
                verify(ROUGH_DIGITS < DIGITS);
                using rough_t          = bmp::number<bmp::mpfr_float_backend<ROUGH_DIGITS>>;
                using rough_interval_t = bmp::number<bmp::mpfi_float_backend<ROUGH_DIGITS>>;
                using rough_VectorX   = Eigen::Matrix<rough_interval_t, Eigen::Dynamic, 1>;
                using rough_MatrixX   = Eigen::Matrix<rough_interval_t, Eigen::Dynamic, Eigen::Dynamic>;

                rough_interval_t rough_rho_A(rho_A),
                                 rough_rho_C(rho_C);

                rough_VectorX d_C(n), inv_d_A(n);
                d_C(0) = rough_interval_t(1) / 2;
                inv_d_A(0) = 2;
                for (int k = 1; k < n; k++) {
                    d_C(k) = sqrt(pow(rough_rho_C, 2*k) + pow(rough_rho_C, -2*k)) / 2;
                    inv_d_A(k) = 2 / sqrt(pow(rough_rho_A, 2*k) + pow(rough_rho_A, -2*k));
                }

                rough_interval_t K_AC_sq = 1;
                for (int k = 1; k < n; k++) {
                    rough_interval_t num = pow(pow(rough_rho_A, k) + pow(rough_rho_A, -k), 2);
                    rough_interval_t den = pow(rough_rho_C, 2*k) + pow(rough_rho_C, -2*k);
                    K_AC_sq += num / den;
                }
                rough_interval_t K_AC = sqrt(K_AC_sq);

                rough_MatrixX DQD_rough(n, n);
                rough_t max_DQD_width = 0;
                for (int j = 0; j < n; j++) {
                    for (int k = 0; k < n; k++) {
                        DQD_rough(j, k) = rough_interval_t(d_C(j) * Q(j, k) * inv_d_A(k));
                        max_DQD_width = max(max_DQD_width, bmp::width(DQD_rough(j, k)));
                    }
                }
                //std::cout << "Max width of the intervals in DQD: " << max_DQD_width
                //    << "  [bad if large]\n";
                verify(max_DQD_width < 0.001);

                rough_interval_t DQD_norm = interval_root_ns::matrix_L2_norm(DQD_rough);

                interval_t r = K_AC * DQD_norm;
                r = bmp::upper(r);
                return r;
            };

            // norm of I - \bpi between ellipses with
            // parameters rho_1 and rho_2
            auto norm_I_pi = [N] (interval_t rho_1, interval_t rho_2) {
                verify(rho_1 > rho_2);
                interval_t norm = 8 / (pow(rho_1 / rho_2, N - 1) * log(rho_1 / rho_2));
                norm = bmp::upper(norm);
                return norm;
            };

            // more norms
            interval_t norm_I_pi_C_A = norm_I_pi(rho_C_, rho_A_),
                       norm_pi_C_A = 1 + norm_I_pi_C_A;

            interval_t norm_L_A_C = bmp::upper(cheb_sum(norm_point_C_)(0));

            interval_t norm_Delta_A_C = 1 + norm_L_A_C;
            norm_Delta_A_C = bmp::upper(norm_Delta_A_C);

            interval_t norm_Delta_bDelta_W_A = norm_I_pi_C_A * norm_L_A_C;
            norm_Delta_bDelta_W_A = bmp::upper(norm_Delta_bDelta_W_A);

            const MatrixXi bDelta = L - u * iota.transpose();
            MatrixXi I_bDelta = MatrixXi::Identity(N, N) - bDelta;
            MatrixXi R = approx_inverse(I_bDelta);

            MatrixXi RmI = R - MatrixXi::Identity(R.rows(), R.cols());
            interval_t rho_AC = sqrt(rho_A_ * rho_C_);
            interval_t norm_R_A_A = 1 + norm_Q(RmI, rho_A_, rho_AC);

            MatrixXi I_minus_I_bDelta_R = MatrixXi::Identity(N, N) - I_bDelta * R;
            interval_t norm_I_minus_I_bDelta_R_A_A = norm_Q(I_minus_I_bDelta_R, rho_A_, rho_A_);

            interval_t norm_Z_A_A = 1 + norm_R_A_A * norm_pi_C_A * norm_Delta_A_C;
            norm_Z_A_A = bmp::upper(norm_Z_A_A);

            interval_t norm_E_A_A = norm_I_minus_I_bDelta_R_A_A * norm_pi_C_A * norm_Delta_A_C
                + norm_I_pi_C_A * norm_L_A_C * norm_Z_A_A;
            norm_E_A_A = bmp::upper(norm_E_A_A);

            std::cout << "Bounding error of h; norms:\n"
                << "  norm_I_pi_C_A: " << norm_I_pi_C_A
                << ", norm_L_A_C: " << norm_L_A_C << "\n"
                << "  norm_Delta_A_C: " << norm_Delta_A_C
                << ", norm_Delta_bDelta_W_A: " << norm_Delta_bDelta_W_A << "\n"
                << "  norm_R_A_A: " << norm_R_A_A
                << ", norm_pi_C_A: " << norm_pi_C_A << "\n"
                << "  norm_I_minus_I_bDelta_R_A_A: " << norm_I_minus_I_bDelta_R_A_A
                << ", norm_Z_A_A: " << norm_Z_A_A
                << ", norm_E_A_A: " << norm_E_A_A << "\n";

            verify(norm_I_minus_I_bDelta_R_A_A < 1);
            verify(norm_E_A_A < 1);

            interval_t norm_inv_I_Delta_A_A = norm_Z_A_A / (1 - norm_E_A_A);
            norm_inv_I_Delta_A_A = bmp::upper(norm_inv_I_Delta_A_A);

            interval_t C_h_A = norm_inv_I_Delta_A_A * norm_Delta_bDelta_W_A;
            C_h_A = bmp::upper(C_h_A);

            meta.rho_A = rho_A_;

            interval_t norm_h_A = meta.h.ellipse_norm(rho_A_);
            norm_h_A = bmp::upper(norm_h_A);
            std::cout << "Bound on norm of h in A: " << norm_h_A << "\n";

            {   // error
                interval_t err = C_h_A * norm_h_A;
                meta.err = bmp::upper(err);
            }

            //std::cout << "meta.err: " << meta.err << "\n";

            return meta;
        }

        // *** ABEL FUNCTIONS ***
        // * sum for \tA(t), or abel_t, with a provided array of coefficients, without the error term
        template <typename var_t, typename coef_t> requires
            (type_one_of<var_t, real_t, complex_t> && type_one_of<coef_t, VectorXr>) ||
            (type_one_of<var_t, interval_t, complex_interval_t> && type_one_of<coef_t, VectorXi>)
        Vector2<var_t> abel_t_sum(const var_t &t, const coef_t &coef) const {
            verify(coef.size() > 3);
            int n = coef.size() - 3;
            var_t A = coef(0) * t + coef(1) * log(t) + coef(2),
                  dA = coef(0) + coef(1) / t;

            const var_t ti = var_t(1) / t;

            var_t A_tail(0), dA_tail(0);

            // Horner's method
            for (int j = n; j >= 1; j--) {
                A_tail = coef(2 + j) + ti * A_tail;
                dA_tail = var_t(j * coef(2 + j)) + ti * dA_tail;
            }
            A += ti * A_tail;
            dA -= ti * ti * dA_tail;

            return Vector2<var_t>(A, dA);
        }
        // * non-interval version
        template <typename var_t> requires type_one_of<var_t, real_t, complex_t>
        Vector2<var_t> abel_t(const var_t &t) const {
            return abel_t_sum(t, abel_.coef_ni);
        }
        // * interval version
        template <typename var_t> requires type_one_of<var_t, interval_t, complex_interval_t>
        Vector2<var_t> abel_t(const var_t &t) const {
            return abel_t_sum(t, abel_.coef) + abel_t_error(t);
        }
        // * interval A(x)
        template <typename var_t> requires type_one_of<var_t, interval_t, complex_interval_t>
        Vector2<var_t> abel(const var_t &x) const {
            const var_t g = gamma_;
            var_t t = pow(x, -g);
            Vector2<var_t> A = abel_t(t);
            return Vector2<var_t>(A(0), -g * (t / x) * A(1));
        }

        // inverse
        // * non-interval version in t, Newton method
        template <typename var_t> requires type_one_of<var_t, real_t, complex_t>
        Vector2<var_t> abel_t_inv(const var_t &a) const {
            var_t t = a / abel_.coef_ni(0);
            Vector2<var_t> A;
            for (int i=0; i < 1000; i++) {
                A = abel_t(t);
                if (abs(A(0) - a) < 1000 * real_eps_) {
                    verify(i < 256);
                    break;
                }
                t -= (A(0) - a) / A(1);
            }
            return Vector2<var_t>(t, var_t(1) / A(1));
        }
        // * real interval version in t
        Vector2i abel_t_inv(const interval_t &a) const {
            Vector2r g = abel_t_inv<real_t>(bmp::median(a));
            // an interval enclosing the root
            // FIXME: look at the constants 16 and 0.0001
            interval_t guess = g(0) + 16 * g(1) * (bmp::width(a) + 0.0001) * interval_t(-1, 1);

            auto f = [this, &a] (const interval_t &t) {
                Vector2i r = abel_t(t);
                r(0) -= a;
                return r;
            };
            return interval_root_ns::interval_newton(f, guess);
        }
        // * complex interval version in t
        Vector2ci abel_t_inv(const complex_interval_t &w) const {
            auto m = [] (complex_interval_t x) {
                using bmp::median;
                return complex_t(median(x.real()), median(x.imag()));
            };
            complex_interval_t t0 = abel_t_inv<complex_t>(m(w))(0),
                               w0 = abel_t(t0)(0);
            // Mean Value Theorem is, with some q,
            // \tA^{-1}(w) \subset t_0 + (w - w0) (\tA^{-1})'(q)
            // if rhs is in \tP_1
            complex_interval_t guess = t0 + (w - w0) * abel_.tA_inv_prime_c;
            verify(LOWER(guess.real()) >= abel_.r1);
            //return Vector2ci{guess, interval_t(1) / abel_t(guess)(1)};
            auto f = [this, &w] (const complex_interval_t &t) {
                Vector2ci r = abel_t(t);
                r(0) -= w;
                return r;
            };
            return interval_root_ns::complex_krawczyk(f, guess);
        }
        // * interval version in x
        template <typename var_t> requires type_one_of<var_t, interval_t, complex_interval_t>
        Vector2<var_t> abel_inv(const var_t &a) const {
            Vector2<var_t> Ai = abel_t_inv(a);
            const var_t &t = Ai(0), &dAt = Ai(1);
            var_t x = pow(t, -var_t(gamma_inv_));
            return Vector2<var_t>(x, -(x / t) * gamma_inv_ * dAt);
        }

        // error term for abel_t
        template <typename i_t> requires type_one_of<i_t, interval_t, complex_interval_t>
        Vector2<i_t> abel_t_error(const i_t &t) const {

            // check if we are in the right region where we can compute the
            // Abel function accurately
            if constexpr (type_one_of<i_t, complex_interval_t>)
                verify( bmp::lower(t.real()) >= abel_.r_good );
            else
                verify( bmp::lower(t) >= abel_.r_good );

            // ir_t is the underlying real interval type
            using ir_t = std::conditional_t<
                type_one_of<i_t,complex_interval_t>,  interval_t,  i_t
                >;

            ir_t factor0 = abel_.C0 * pow(abs(t), -abel_.n),
                 window0 (-bmp::upper(factor0), bmp::upper(factor0)),
                 factor1 = abel_.C0 * pow(abs(t) - 1, -abel_.n),
                 window1 (-bmp::upper(factor1), bmp::upper(factor1));

            Vector2<i_t> r;
            if constexpr (type_one_of<i_t, complex_interval_t>) {
                r(0) = complex_interval_t(window0, window0);
                r(1) = complex_interval_t(window1, window1);
            } else {
                r(0) = window0;
                r(1) = window1;
            }

            return r;
        }

        // Akiyama–Tanigawa algorithm for even Bernoulli numbers B_{2 k}, k = 0, 1, ..., p
        static VectorXi bernoulli2k(int p) {
            // we work in arbitrary precision integers
            using int_t = bmp::mpz_int;
            using VectorXint = Eigen::Matrix<int_t, Eigen::Dynamic, 1>;

            VectorXi B2(p+1);
            VectorXint A(2*p+1);

            int_t fact = 1;
            for (int m = 0; m <= 2*p; m++) {
                A(m) = fact;
                fact *= m + 1;
                for (int j = m; j >= 1; j--)
                    A(j - 1) = j * ((m + 1) * A(j - 1) - A(j));
                if (m % 2 == 0)
                    B2(m / 2) = interval_t(A(0)) / interval_t(fact);
            }
            return B2;
        }

};  // class LSV

template <int PREC>
void LSV<PREC>::compute_ellipses() {
    using i_t = interval_t;

    // sector
    theta_C_ = min(
            bmp::lower(i_t(pi_ / 2)),
            bmp::lower(i_t(pi_ / (2 * gamma_)))
            );

    i_t sin_theta_C = sin(theta_C_);

    // a rho when the ellipse would touch the sector boundary
    i_t rho_max = sqrt(1 + 8 * pow(sin_theta_C, 2))
        + sqrt(i_t(8)) * sin_theta_C;

    // C: decrease it a bit, so it is away from the sector boundary
    rho_C_ = pow(rho_max, interval_t(7) / 8);
    rho_C_ = bmp::lower(rho_C_);

    // A
    i_t s_A = 1 + (rho_C_ + 1 / rho_C_) / 2;
    rho_A_ = (s_A + sqrt(s_A * s_A - 4)) / 2;
    rho_A_ = bmp::upper(rho_A_);

    // C+
    rho_C_plus_ = exp((4 * log(rho_max) + 1 * log(rho_C_)) / 5);
    rho_C_plus_ = bmp::lower(rho_C_plus_);

    // A+
    i_t s_A_plus = 1 + (rho_C_plus_ + 1 / rho_C_plus_) / 2;
    rho_A_plus_ = (s_A_plus + sqrt(s_A_plus * s_A_plus - 4)) / 2;
    rho_A_plus_ = bmp::upper(rho_A_plus_);

    auto norm_point = [g = gamma_, g_inv = gamma_inv_, pi = pi_]
        (const interval_t& rho) -> interval_t {
            interval_t a = (rho + 1 / rho) / 8,
                       b = (rho - 1 / rho) / 8;

            int steps = 1024;
            interval_t dt = pi / steps;

            interval_t min_L, min_U;
            for (int i = 0; i < steps; ++i) {
                interval_t t = interval_t(i, i + 1) * dt;

                interval_t x = interval_t(3) / 4 - a * cos(t),
                           y = b * sin(t);
// {0.265303,0.26531}, norm_point_C_: {0.138778,0.138803}
                interval_t r = sqrt(x * x + y * y),
                           phi = atan2(y, x);

                // real part of (x + i y)^\gamma
                interval_t re = pow(r, g) * cos(g * phi);

                if (i == 0 || bmp::lower(re) < min_L) min_L = bmp::lower(re);
                if (i == 0 || bmp::upper(re) < min_U) min_U = bmp::upper(re);
            }
            verify(min_L > 0);
            return pow(interval_t(min_L, min_U), g_inv);
        };
    norm_point_C_plus_ = norm_point(rho_C_plus_);
    norm_point_C_ = norm_point(rho_C_);
    norm_point_A_ = norm_point(rho_A_);

    verify(0 < rho_A_ && rho_A_ < rho_C_
            && rho_A_ < rho_A_plus_ && rho_C_ < rho_C_plus_);
    verify(0 < bmp::lower(norm_point_C_plus_)
            && bmp::lower(norm_point_C_plus_) < bmp::lower(norm_point_C_)
            && bmp::lower(norm_point_C_) < bmp::lower(norm_point_A_));
}

template <int PREC>
LSV<PREC>::abel_meta_t LSV<PREC>::compute_abel_stuff(int n, bool rough) const {
    abel_meta_t abel;

    using r_t = real_t;
    using i_t = interval_t;

    verify(n > 0);
    abel.n = n;

    abel.coef.resize(n + 3);
    abel.coef_ni.resize(n + 3);

    verify(0 < rho_A_ && rho_A_ < rho_C_);

    {   // first compute non-constant coefficients (am1, al, a1, a2, ...) of the Abel function
        VectorXi b = VectorXi::Zero(abel.n + 2);
        b(0) = -1;

        MatrixXi A = abel_matrix(n); // lower triangular

        // brute force solve lower triangular matrix
        // instead of using Eigen that can fail in interval arithmetic:
        //VectorXi x = abel_matrix(n).template triangularView<Eigen::Lower>().solve(b);
        //VectorXi x = interval_root_ns::linear_krawczyk(A, b);

        VectorXi xx(abel.n + 2);
        for (int k = 0; k < n + 2; k++) {
            i_t s = 0;
            for (int j = 0; j < k; j++) {
                s += A(k,j) * xx(j);
            }
            xx(k) = (b(k) - s) / A(k,k);
        }

        abel.coef(0) = xx(0);
        abel.coef(1) = xx(1);
        abel.coef(2) = 0;
        for (int j = 2; j <= n + 1; j++) {
            abel.coef(j + 1) = xx(j);
        }
    }

    {   // compute r, C0  // TODO: RECHECK
        auto binom = [](const i_t& x, int k) -> i_t {
            i_t r = 1;
            for (int i = 0; i < k; i++) {
                r *= (x - i) / (i + 1);
            }
            return r;
        };

        i_t b = pow(2, gamma_);
        abel.r = b * (gamma_ + 1);

        i_t z = 1 / abel.r,
            bz = 1 / (gamma_ + 1); // b * z;

        // G(z) evaluated at z = r^{-1}
        i_t G_z = abs(abel.coef(0)) / z * (pow(1 - bz, -gamma_) - 1)
                - abs(abel.coef(1)) * gamma_ * log1p(-bz);
        for (int k = 1; k <= n; k++)
            G_z += abs(abel.coef(2 + k)) * pow(z, k)
                * (pow(1 - bz, -k * gamma_) - 1);

        // coefficients c(j) = c_j
        auto c_val = [&coef = abel.coef, n, &gamma = gamma_, &binom, &b]
            (int j) -> i_t {
            if (j == 0) return 0; // c_0 = 0 by design

            i_t r = coef(0) * pow(b, j + 1) * binom(-gamma, j + 1);

            // (-1)^{j-1}
            i_t sign = (j % 2 == 0) ? -1 : 1;
            // a_ell = -coef(1)
            r -= coef(1) * gamma * sign * pow(b, j) / j;

            int max_k = std::min(n, j - 1);
            for (int k = 1; k <= max_k; k++) {
                r += coef(2 + k) * pow(b, j - k) * binom(k * gamma, j - k);
            }
            return r;
        };

        // coefficients g(j) = g_j
        auto g = [&coef = abel.coef, n, &gamma = gamma_, &binom, &b]
            (int j) -> i_t {
            if (j == 0)
                return abs(coef(0)) * b * gamma;

            i_t r = abs(coef(0)) * pow(b, j + 1)
                * binom(j + gamma, j + 1);
            r += abs(coef(1)) * gamma * pow(b, j) / j;

            int max_k = std::min(n, j - 1);
            for (int k = 1; k <= max_k; k++) {
                r += abs(coef(2 + k)) * pow(b, j - k)
                    * binom(j - k + k * gamma - 1, j - k);
            }
            return r;
        };

        // number of extra terms
        int K = rough ? 128 : 2 * n;

        // sum_{j=0}^{n+K} g_j z^j
        i_t sum_g = 0;
        for (int j = 0; j <= n + K; j++) {
            sum_g += g(j) * pow(z, j);
        }

        // sum_{j=n+1}^{n+K} |c_j| z^j
        i_t sum_c_abs = 0;
        for (int j = n + 1; j <= n + K; j++) {
            sum_c_abs += abs(c_val(j)) * pow(z, j);
        }

        i_t M = pow(abel.r, n + 1) * (sum_c_abs + G_z - sum_g);

        i_t I = sqrt(pi_) / 2
            * bmp::tgamma(i_t(n) / 2) / bmp::tgamma(i_t(n + 1) / 2);

        abel.C0 = 2 * M * I / (gamma_ * b);
        abel.C0 = bmp::upper(abel.C0);
    }

    // find a "good" value of r, for which  C0 / (r-1)^n is small
    if (rough) {
        abel.r_good = abel.r;
    } else {
        i_t accuracy = pow(i_t(10), - NEED_DIGITS_ - 2);
        abel.r_good = 1 + bmp::upper(pow(abel.C0 / accuracy, i_t(1) / i_t(n)));

        abel.r_good = max(abel.r_good, abel.r + r_t(1));
    }

    // now we can call abel_t_sum(*, abel.coef),
    // although the constant term is still zero

    i_t r1_min_A;
    {   // r1 should be large enough so that preimage of the petal
        // under the right branch is comfortably inside the ellipse A; use
        //      dist_P1_to_A >= dist_half_A - r1^{-1/gamma}/2
        i_t dist_half_A = bmp::lower(i_t((rho_A_ + 1 / rho_A_) / 8 - i_t(1) / 4));
        verify(dist_half_A > 0);
        r1_min_A = pow(1.9375 * dist_half_A, -gamma_);
        r1_min_A = bmp::upper(r1_min_A);
    }

    const i_t &am1 = abel.coef(0);
    verify(am1 > 0);

    {   // r1, C1
        // increase r1 until C1 is significantly smaller than a_{-1}
        verify(am1 > 0);
        i_t max_C1 = am1 / (rough ? 4 : 16);
        max_C1 = bmp::lower(max_C1);

        for (abel.r1 = max(abel.r_good + 1, r1_min_A); ; abel.r1 += 1) {
            abel.r1 = bmp::upper(abel.r1); // to be safe
            i_t iC1 = abs(abel.coef(1)) / abel.r1 + abel.C0 / pow(abel.r1 - 1, n);
            for (int k = 1; k <= n; k++)
                iC1 += k * abs(abel.coef(2 + k)) / pow(abel.r1, k + 1);

            if (bmp::upper(iC1) < max_C1) {
                abel.C1 = bmp::upper(iC1);
                break;
            }
        }

        i_t C1am1 = abel.C1 / am1;
        abel.varkappa0 = (am1 - abel.C1) / (am1 + abel.C1);
        abel.varkappa0 = bmp::lower(abel.varkappa0);

        // TODO: some EM sums work better with varkappa1 = varkappa0, while
        // other sums need varkappa1 < varkappa0. We could treat them
        // separately, but this requires separate sets of all constants
        abel.varkappa1 = 15 * abel.varkappa0 / 16;
        abel.varkappa1 = bmp::lower(abel.varkappa1);

        abel.am1_minus_C1 = bmp::lower(i_t(
                    am1 - abel.C1
                    ));
    }
    {   // tA_inv_prime_c
        interval_t aC = pow(abel.coef(0), 2) - pow(abel.C1, 2),
                   ap = abel.coef(0) / aC,
                   Cp = abel.C1 / aC;
        abel.tA_inv_prime_c = complex_interval_t(
                interval_t(LOWER(ap - Cp), UPPER(ap + Cp)),
                interval_t(LOWER(-Cp), UPPER(Cp))
                );
    }

    {   // C2
        abel.C2 = 2 * abel.C1 + abs(abel.coef(1)) / abel.r1;
        for (int k = 1; k <= n; k++) {
            abel.C2 += k * (k + 1) * abs(abel.coef(2 + k))
                / pow(abel.r1, k + 1);
        }
        abel.C2 += 2 * abel.C0 * abel.r1 / pow(abel.r1 - 1, n);

        abel.C2 = bmp::upper(abel.C2);
    }

    // L, nu, M
    if (!rough) {
        verify(abel.r1 > 0 && rho_C_ > 0 && abel.varkappa1 > 0 && N_ > 0);

        // exponential factor which should be outweighed by
        // L / (pi e nu varkappa_1)
        i_t fatty = pow(i_t(10), NEED_DIGITS_ + 2);

        i_t L_nu_factor = 24 + PREC_ / 16;
        i_t L =  log(fatty) / (2 * log(L_nu_factor));
        i_t nu = L_nu_factor * L / (e_ * pi_ * abel.varkappa1);

        abel.L = int(ceil(bmp::upper(L)));
        abel.nu = bmp::upper(nu);

        // M is the number of points on the circle
        abel.halfM = int(ceil(bmp::upper(i_t(
                        log(fatty) / 2
                        ))));
        if (abel.halfM < abel.L)
            abel.halfM = abel.L;
        abel.M = 2 * abel.halfM;
    }

    // Nstar
    if (!rough) {
        // (instead of Caroline's Nstar = int(ceil(nu + mlogeps_)),
        // we slowly increase Nstar until the constraints are satisfied)

        // We need t \geq r_1 + \nu / (a_{-1} + C_1) for the EM
        // approximation to apply
        i_t t_good_for_EM = abel.r1 + abel.nu / (am1 + abel.C1);
        t_good_for_EM = bmp::upper(t_good_for_EM);

        // max error factor in C_\psi, we just choose
        abel.max_kappa_ratio = 8;

        // compute the minimal t for which this factor works,
        i_t t_good_for_kappa;
        {
            i_t C = abel.varkappa1 * abel.nu / abel.am1_minus_C1,
                D = 1 + 2 * abel.C1 / abel.am1_minus_C1,
                E = pow(abel.max_kappa_ratio / D, gamma_ / (gamma_ + 1));
            verify(E > 1);

            // want t / (t - C) <= E
            t_good_for_kappa = C * E / (E - 1);
            t_good_for_kappa = bmp::upper(t_good_for_kappa);
        }

        i_t t_good = max(max(abel.r_good, t_good_for_kappa), t_good_for_EM);

        i_t Ar1 = abel_t_sum(abel.r1, abel.coef)(0);
        i_t x = 1, t = 1;

        for (abel.Nstar = 1; ; abel.Nstar++) {
            x = left_inv(x)(0);
            t = pow(x, -gamma_);

            if (bmp::lower(t) > t_good) {
                r_t min_At = bmp::upper(i_t(
                        Ar1 + abel.nu + 1
                        ));
                r_t At = bmp::lower(abel_t_sum(t, abel.coef)(0));
                if (At > min_At)
                    break;
            }
        }
        abel.x_Nstar = bmp::lower(x);

        // Set the constant term so that A(1) is approximately 0,
        // not trying to control the accuracy...
        // Since we should have A(t) = Nstar:
        abel.coef(2) = 0;
        abel.coef(2) = abel.Nstar - bmp::median(abel_t_sum(t, abel.coef)(0));
    }

    // populate the non-interval coefficients
    for (int k = 0; k <= abel.n + 2; k++)
        abel.coef_ni(k) = bmp::median(abel.coef(k));

    // bound the distance from the preimage of the petal (\cP_1)^{1 / \gamma} under
    // the second branch to the boundary of ellipse A
    abel.dist_P1_to_A = (rho_A_ + 1 / rho_A_) / 8 - i_t(1) / 4 - pow(abel.r1, - gamma_inv_) / 2;
    abel.dist_P1_to_A = bmp::lower(abel.dist_P1_to_A);
    verify(abel.dist_P1_to_A > 0);

    // sanity checks
    verify( abel.r > 0 );
    verify( abel.C0 > 0 );
    verify( abel.r_good > 0 );
    verify( abel.r_good >= abel.r );
    verify( abel.r1 > abel.r_good );
    verify( abel.C1 > 0 );
    verify( abel.C2 > 0 );
    verify( abs(abel.tA_inv_prime_c) > 0 );
    verify( abel.varkappa0 > abel.varkappa1 && abel.varkappa1 > 0 );
    verify( abel.am1_minus_C1 > 0 );
    if (!rough) {
        verify( abel.nu > 0 );
        verify( abel.x_Nstar > 0 );
        verify( abel.L > 0 && abel.halfM >= abel.L
                && abel.M == 2 * abel.halfM);
        verify(2 * pi_ * e_ * abel.nu * abel.varkappa1 > 2 * abel.L - 1);
    }

    return abel;
}

// precompute the constant part of the error in cheb_sum
template <int PREC>
void LSV<PREC>::compute_sum_small_const_error() {
    const interval_t
        &nu = abel_.nu,
        &vk = abel_.varkappa1;

    interval_t Lfac = 1;
    for (int ell = 1; ell <= 2 * abel_.L + 1; ell++)
        Lfac *= ell;

    // R_L term without C_\psi
    interval_t R_L = Lfac * nu
        / (abel_.L * pow(2 * pi_ * nu * vk, 2 * abel_.L + 1));

    // Chebyshev polynomials
    interval_t E = R_L;

    // error in D_L without C_\psi
    E += pi_ * pi_ * e_ *e_ * nu * vk /
        ( 3 * sqrt(interval_t(2 * abel_.L - 1)) *
          (pow((2 * pi_ * e_ * nu * vk) / (2 * abel_.L - 1), 2) - 1) *
          (exp(interval_t(abel_.M)) - 1)
        );

    // maxima of Chebyshev polynomials in the petal Re(t) > r1
    VectorXi cheb_max_r1(N_);
    {
        interval_t q = 2 * pow(abel_.r1, - gamma_inv_),
                   qq = 1 + q + sqrt(pow(q + 1, 2) - 1);
        for (int i = 0; i < N_; i++)
            cheb_max_r1(i) = (pow(qq, i) + pow(qq, -i)) / 2;
    }

    VectorXi EE = E * cheb_max_r1;

    for (int i = 0; i < N_; i++) {
        verify(EE(i) > 0);
        real_t ei = bmp::upper(EE(i));
        EE(i) = interval_t(-ei, ei);
    }

    cheb_sum_small_const_error_ = EE;

    return;
}

template <int PREC>
LSV<PREC>::MatrixXi LSV<PREC>::abel_matrix(int n) const {
    // X is a KAbel+1 by KAbel+1 matrix where the columns contain coefficients at 1, 1/t, 1/t^2, ... for:
    // * first column: coefficients of t(left(z))
    // * second column: coefficients of log(t(left(z)))
    // * 2+n column: coefficients of t(left(z))^{-k} - t^{-k}
    MatrixXi X = MatrixXi::Zero(n + 2, n + 2);
    const interval_t
        &g = gamma_,
        b = pow(2, g);
    interval_t c;

    c = - g * b;
    for (int j = 0; j <= n + 1; j++) {
        X(j, 0) = c;
        c *= b * (-g - (j + 1)) / (j + 2);
    }
    c = - g * b;
    for (int j = 1; j <= n + 1; j++) {
        X(j, 1) = c / j;
        c *= -b;
    }
    for (int k = 1; k <= n; k++) {
        c = 1;
        for (int j = k + 1; j <= n + 1; j++) {
            c *= (k * g - (j - k - 1)) * b / (j - k);
            X(j, k + 1) = c;
        }
    }
    return X;
}

template <int PREC>
const LSV<PREC>::interval_t LSV<PREC>::e_ = exp(interval_t(1));

template <int PREC>
const LSV<PREC>::interval_t LSV<PREC>::pi_ = 4 * atan(interval_t(1));

template <int PREC>
const LSV<PREC>::real_t LSV<PREC>::real_eps_ = std::numeric_limits<real_t>::epsilon();

template <int PREC>
const LSV<PREC>::real_t LSV<PREC>::real_eps_sqrt_ = sqrt(std::numeric_limits<real_t>::epsilon());

}  // namespace lsv_ns
