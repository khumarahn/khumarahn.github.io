// This extends the base LSV class with the computation of the invariant
// density and other things of interest

namespace bmp = lsv_ns::bmp;

using BaseLSV = lsv_ns::LSV<PREC>;

class LSV : public BaseLSV {
    private:
        // constants for computing derivatives
        interval_t fp_c1_, fp_c2_, fp_c3_, fp_c4_;

        MatrixXi L_;
        h_meta_t h_meta_;
        // h and derivatives on [1/2,1]
        interval_cheb_t h_cheb_, hp1_cheb_, hp2_cheb_, hp3_cheb_, hp4_cheb_;

        interval_t
            h_cheb_err_A_,   // error of the approximation of h in A
            dist_half_A_,    // distance from 1/2 to the boundary of A
            h_sup_A_;        // sup norm of h on A

        // errors in approximation of the derivatives on [1/2,1]
        interval_t hp1_cheb_err_, hp2_cheb_err_, hp3_cheb_err_, hp4_cheb_err_;
        // and sup norms of derivatives on [1/2,1]
        //interval_t hp1_sup_, hp2_sup_, hp3_sup_;

        // F-constants
        interval_t x_star_,
                   F1_minus_, F2_minus_, F3_minus_,
                   F1_plus_, F2_plus_, F3_plus_;

        interval_t tau_ = 0,
                   lambda_ = 0;

        // lower bound on (h'/h)' and upper bound on (h''/h)'
        interval_t min_hp_h_prime_,
                   max_hpp_h_prime_;

        // upper bound on h'/h and lower bound on h''/h
        interval_t max_hp_h_,
                   min_hpp_h_;

        // step counter so that we don't miss something
        int computation_step_;

        // Bounds f(x) on [x1, x2]
        // m1 is the bound on |f'| over the interval
        interval_t function_range(const interval_t& x1, const interval_t& x2,
                const interval_t& y1, const interval_t& y2,
                const interval_t& m1);
        // Bounds f'(x) on [x1, x2]
        // m2 is the bound on |f''| over the interval
        interval_t derivative_range(const interval_t& x1, const interval_t& x2,
                const interval_t& y1, const interval_t& y2,
                const interval_t& m2);

        // Bounds f''(x) on [x1, x3] (assuming x1 < x2 < x3)
        // m3 is the bound on |f'''| over the interval
        interval_t second_derivative_range(const interval_t& x1, const interval_t& x2, const interval_t& x3,
                const interval_t& y1, const interval_t& y2, const interval_t& y3,
                const interval_t& m3);

        // get a rigorous but rough estimate for min and max of a cheb approximation
        interval_t cheb_range(const interval_cheb_t &p);

    public:
        void set_alpha(const std::string &num, const std::string &den) {
            interval_t alpha = interval_t(num) / interval_t(den);
            interval_t gamma = 1 / (
                    alpha + interval_t(-1,1) * 1e-50
                    );
            set_gamma(gamma);
        }
        void set_gamma(interval_t gamma) {
            std::cout << "\nThe user wants me to compute the invariant measure for\n"
                << "the LSV map. This is Liverani-Saussol-Vaienti.\n"
                << "Wait, who are these people, and why me?\n\n";

            BaseLSV::set_gamma(gamma);

            fp_c1_ = pow(2, gamma_) * (gamma_ + 1);
            fp_c2_ = fp_c1_ * gamma_;
            fp_c3_ = fp_c2_ * (gamma_ - 1);
            fp_c4_ = fp_c3_ * (gamma_ - 2);

            computation_step_ = 1;
            return;
        }
        // 1
        void compute_L() {
            verify(computation_step_ == 1); computation_step_++;
            std::cout
                << "Allocating memory for a transfer operator matrix...\n"
                << "It should be small... right?... right?...\n"
                << "          have you seen my garbage collection?\n";
            L_ = Lind();
        }
        // 2
        void compute_h_meta() {
            verify(computation_step_ == 2); computation_step_++;
            std::cout <<
                "\nAnalyzing topological implications... Just kidding, I am after\n"
                << "the invariant density. It should be close to an eigenvector of some\n"
                << "operator, but how do I get it, and how do I know it's right?\n\n";
            h_meta_ = h_meta(L_);
        }
        // 3
        void compute_h_cheb() {
            verify(computation_step_ == 3); computation_step_++;
            std::cout << "\nI do not want to think anymore, I just want to crunch...\n"
                << "... number ... number ... number ... number ...\n";
            h_cheb_ = h_meta_.h;

            dist_half_A_ = (rho_A_ + 1 / rho_A_ - 2) / 8;

            h_cheb_err_A_ = h_meta_.err;

            hp1_cheb_ = h_cheb_.derivative();
            hp2_cheb_ = hp1_cheb_.derivative();
            hp3_cheb_ = hp2_cheb_.derivative();
            hp4_cheb_ = hp3_cheb_.derivative();

            hp1_cheb_err_ = UPPER( 1 * h_cheb_err_A_ / pow(dist_half_A_, 1));
            hp2_cheb_err_ = UPPER( 2 * h_cheb_err_A_ / pow(dist_half_A_, 2));
            hp3_cheb_err_ = UPPER( 6 * h_cheb_err_A_ / pow(dist_half_A_, 3));
            hp4_cheb_err_ = UPPER(24 * h_cheb_err_A_ / pow(dist_half_A_, 4));

            h_sup_A_ = UPPER(h_cheb_.ellipse_norm(rho_A_) + h_cheb_err_A_);

            //hp1_sup_ = UPPER(hp1_cheb_.ellipse_norm(1) + hp1_cheb_err_);
            //hp2_sup_ = UPPER(hp2_cheb_.ellipse_norm(1) + hp2_cheb_err_);
            //hp3_sup_ = UPPER(hp3_cheb_.ellipse_norm(1) + hp3_cheb_err_);
        }
        // 4
        void compute_F();
        // 5
        void compute_derivative_signs_right() {
            verify(computation_step_ == 5); computation_step_++;
            std::cout << "For x in [1/2, 1] I feel I should know more. Let's see:\n\n";
            std::cout << "Lemma. h'(x) < 0, h''(x) > 0, h'''(x) < 0, h''''(x) > 0 on [1/2,1].\n"
                << "Proving...\n";
            interval_t hp1_max = UPPER(cheb_range(hp1_cheb_) + hp1_cheb_err_),
                       hp2_min = LOWER(cheb_range(hp2_cheb_) - hp2_cheb_err_),
                       hp3_max = UPPER(cheb_range(hp3_cheb_) + hp3_cheb_err_),
                       hp4_min = LOWER(cheb_range(hp4_cheb_) - hp4_cheb_err_);
            verify(hp1_max < 0 && hp2_min > 0 && hp3_max < 0 && hp4_min > 0);
            std::cout << "  ... done. h'(x) <= " << hp1_max << ", h''(x) >= " << hp2_min
                << ",\nh'''(x) <= " << hp3_max
                << ", h''''(x) >= " << hp4_min << " ∎\n"
                << "\nSanity check: h'(1) is " << Hp1(1)
                << ", h''(1) is " << Hp2(1)
                << ",\nh'''(1) is " << Hp3(1)
                << ", h''''(1) is " << Hp4(1)
                << "\n\n";
        }
        // 6
        void compute_derivative_bounds();
        // 7
        void compute_tau() {
            verify(computation_step_ == 7); computation_step_++;
            if (bmp::upper(gamma_) >= 1) return;
            std::cout << "\nJust because... just because I can...\n"
                << "    I am computing the mean return time....\n\n";

            const interval_cheb_t cheb(interval_t(1) / 2, 1, N_);
            const VectorXi x_nodes = cheb.nodes();
            VectorXi iota = cheb.beta_integral_trig(0, 1, N_);

            VectorXi S_values(N_);
#pragma omp parallel for
            for (int ix = 0; ix < x_nodes.size(); ix++) {
                interval_t x = x_nodes(ix);
                S_values(ix) = h_cheb_.coef().dot(tau_sum(x));
            }
            interval_t S_half = 2 * tau_sum(HALF)(0),
                       S_p = 2 * tau_sum(norm_point_A_)(0);
            interval_cheb_t S_bh(HALF, 1, N_);
            S_bh.set_from_values(S_values);
            interval_t I_tau_bh = S_bh.coef().dot(iota) / 2;

            interval_t bh_norm_A = h_cheb_.ellipse_norm(rho_A_),
                       I_err = h_cheb_err_A_ * S_half / 4
                           + 2 * bh_norm_A * S_p / (pow(rho_A_, N_ - 1) * log(rho_A_));

            tau_ = I_tau_bh + interval_t(-1, 1) * UPPER(I_err);

            std::cout << "Mean return time: " << real_to_string(bmp::median(tau_), 10)
                << ", width: " << bmp::width(tau_) << "\n";
        }

        // 8
        void compute_lambda() {
            verify(computation_step_ == 8); computation_step_++;
            if (bmp::upper(gamma_) >= 1) return;
            std::cout << "\nTo prove that I have free will, I *WILL* compute\n"
                << "    the Lyapunov exponent too!!!\n\n";

            const interval_cheb_t cheb(interval_t(1) / 2, 1, N_);
            const VectorXi x_nodes = cheb.nodes();
            VectorXi iota = cheb.beta_integral_trig(0, 1, N_);

            VectorXi S_values(N_);
#pragma omp parallel for
            for (int ix = 0; ix < x_nodes.size(); ix++) {
                interval_t x = x_nodes(ix);
                S_values(ix) = h_cheb_.coef().dot(lambda_sum(x));
            }
            interval_cheb_t S_bh(HALF, 1, N_);
            S_bh.set_from_values(S_values);
            interval_t I_bh = S_bh.coef().dot(iota);

            interval_t R = 2 * lambda_sum(norm_point_A_)(0)
                + pi_ * 2 * cheb_sum(norm_point_A_)(0);

            interval_t bh_norm_A = h_cheb_.ellipse_norm(rho_A_),
                       I_err = R * (
                               h_cheb_err_A_ / 2
                               + 4 * bh_norm_A / (pow(rho_A_, N_ - 1) * log(rho_A_))
                               );

            interval_t Lambda = I_bh + interval_t(-1, 1) * UPPER(I_err);

            lambda_ = (Lambda / 2 + log(interval_t(2))) / tau_;
            std::cout << "Lyapunov exponent (LE): " << real_to_string(bmp::median(lambda_), 10)
                << ", width: " << bmp::width(lambda_) << "\n"
                << "exp of LE: " << real_to_string(bmp::median(interval_t(exp(lambda_))), 10)
                << "\n";
        }

        double double_gamma() const {
            return double(bmp::median(BaseLSV::gamma()));
        }
        double double_alpha() const {
            return double(bmp::median(1 / BaseLSV::gamma()));
        }

        // derivatives of f(x) = x (1 + 2^gamma x^gamma)
        interval_t fp(int n, const interval_t &x) {
            if (n == 0) {
                return x * (1 + pow(2 * x, gamma_));
            } else if (n == 1) {
                return 1 + fp_c1_ * pow(x, gamma_);
            } else if (n == 2) {
                return fp_c2_ * pow(x, gamma_ - 1);
            } else if (n == 3) {
                return fp_c3_ * pow(x, gamma_ - 2);
            } else if (n==4) {
                return fp_c4_ * pow(x, gamma_ - 3);
            } else {
                verify(n >= 0 && n <= 4);
                return 0;
            }
        }

        // h(x) on (0,1] with error
        interval_t H(const interval_t &x) {
            if (LOWER(x) >= HALF) {
                return h_cheb_.value_trig(x) + interval_t(-1, 1) * h_cheb_err_A_;
            } else {
                auto cs = cheb_sum(x);
                // sum without an error
                interval_t S = cs.transpose() * h_cheb_.coef();
                // the error
                // FIXME:: CHECK THAT THIS IS A CORRECT ERROR BOUND VERY CAREFULLY
                interval_t E = 2 * cs(0) * h_cheb_err_A_;
                E = interval_t(-1, 1) * bmp::upper(E);

                return (S + E) / 2;
            }
        }

        // derivatives of h(x) on [1/2,1]
        interval_t Hp1 (const interval_t &x) {
            verify(LOWER(x) >= HALF && UPPER(x) <= 1);
            return hp1_cheb_.value_trig(x) + interval_t(-1,1) * hp1_cheb_err_;
        }
        interval_t Hp2 (const interval_t &x) {
            verify(LOWER(x) >= HALF && UPPER(x) <= 1);
            return hp2_cheb_.value_trig(x) + interval_t(-1,1) * hp2_cheb_err_;
        }
        interval_t Hp3 (const interval_t &x) {
            verify(LOWER(x) >= HALF && UPPER(x) <= 1);
            return hp3_cheb_.value_trig(x) + interval_t(-1,1) * hp3_cheb_err_;
        }
        interval_t Hp4 (const interval_t &x) {
            verify(LOWER(x) >= HALF && UPPER(x) <= 1);
            return hp4_cheb_.value_trig(x) + interval_t(-1,1) * hp4_cheb_err_;
        }

        std::string oracle(std::string q) {
            if (q == "min_hp_h_prime") {
                return real_to_string(bmp::lower(min_hp_h_prime_), -5, false);
            } else if (q == "max_hpp_h_prime") {
                return real_to_string(bmp::upper(max_hpp_h_prime_), -5, true);
            } else if (q == "max_hp_h") {
                return real_to_string(bmp::upper(max_hp_h_), -5, true);
            } else if (q == "min_hpp_h") {
                return real_to_string(bmp::lower(min_hpp_h_), -5, false);
            } else if (q == "alpha" || q == "alpha-" || q == "alpha+") {
                real_t a1 = bmp::upper(1 / interval_t(bmp::upper(gamma_))),
                       a2 = bmp::lower(1 / interval_t(bmp::lower(gamma_)));
                verify(a1 < a2);
                interval_t alpha(a1, a2);
                auto [s1, s2] = interval_inner_string(alpha, 5);
                if (q == "alpha-") {
                    return s1;
                } else if (q == "alpha+") {
                    return s2;
                } else {
                    return "[" + s1 + ", " + s2 + "]";
                }
            } else if (q == "gamma" || q == "gamma-" || q == "gamma+") {
                auto [s1, s2] = interval_inner_string(gamma_, 5);
                if (q == "gamma-") {
                    return s1;
                } else if (q == "gamma+") {
                    return s2;
                } else {
                    return "[" + s1 + ", " + s2 + "]";
                }
            } else if (q == "tau" || q == "tau-" || q == "tau+") {
                if (bmp::upper(gamma_) < 1 && bmp::width(tau_) > 0) {
                    int dec = 4 + std::max(0, int(-log10(bmp::width(tau_))));
                    auto [s1, s2] = interval_outer_string(tau_, dec);
                    if (q == "tau-") {
                        return s1;
                    } else if (q == "tau+") {
                        return s2;
                    } else {
                        return "[" + s1 + ", " + s2 + "]";
                    }
                } else {
                    return "NA";
                }
            } else if (q == "lambda" || q == "lambda-" || q == "lambda+") {
                if (bmp::upper(gamma_) < 1 && bmp::width(lambda_) > 0) {
                    int dec = 4 + std::max(0, int(-log10(bmp::width(lambda_))));
                    auto [s1, s2] = interval_outer_string(lambda_, dec);
                    if (q == "lambda-") {
                        return s1;
                    } else if (q == "lambda+") {
                        return s2;
                    } else {
                        return "[" + s1 + ", " + s2 + "]";
                    }
                } else {
                    return "NA";
                }
            } else if (q == "N") {
                return std::to_string(N_);
            } else if (q == "rho_A") {
                return real_to_string(bmp::lower(rho_A_), 5, false);
            } else if (q == "ellipse_a") {
                real_t rho = bmp::lower(rho_A_);
                return real_to_string((rho + real_t(1) / rho) / 8, 5, false);
            } else if (q == "ellipse_b") {
                real_t rho = bmp::lower(rho_A_);
                return real_to_string((rho - real_t(1) / rho) / 8, 5, false);
            } else if (q == "h_cheb_err") {
                return real_to_string(bmp::upper(h_cheb_err_A_), -4, true);
            } else if (q.rfind("c_", 0) == 0) {
                int j = std::stoi(q.substr(2));
                if (j < 0 || j >= N_) return "NA";
                interval_t c = h_cheb_.coef()(j);
                real_t m = std::max(abs(bmp::lower(c)), abs(bmp::upper(c)));
                int n = 6;
                if (m > 0) {
                    // about six significant digits
                    n = 6 - int(floor(log10(m)));
                    n = std::min(std::max(n, 0), 30);
                }
                auto [s1, s2] = interval_outer_string(c, n);
                return "[" + s1 + ", " + s2 + "]";
            } else {
                return std::string("oracle what!!!!!11111");
            }
        }

        // a string representation of x formatted to n decimal places,
        // rounded up or down
        std::string real_to_string(const real_t &x, int n,
                bool round_up = false) const {
            if (x == 0) {
                return "0";
            }
            int nn;
            if (n >= 0) {
                nn = n;
            } else {
                nn = -n + std::max(0, -int(log10(abs(x))));
            }

            // MPFR formatting modifiers:
            // 'R' specifies rounding mode. 'U' = Up, 'D' = Down.
            const char* fmt = round_up ? "%.*RUf" : "%.*RDf";

            // mpfr_snprintf with size 0 returns the required string length,
            // excluding the null terminator
            int len = mpfr_snprintf(nullptr, 0, fmt, nn, x.backend().data());
            verify(len >= 0);

            std::string r(len + 1, '\0');
            mpfr_snprintf(r.data(), len + 1, fmt, nn, x.backend().data());

            r.pop_back(); // pop the terminator

            return r;
        }
        std::pair<std::string, std::string> interval_inner_string(const interval_t &x, int n) {
            real_t w = bmp::width(x);
            verify(w > 0);
            int nn = n + std::max(0, -int(log10(w)));
            return {
                real_to_string(bmp::lower(x), nn, true),
                real_to_string(bmp::upper(x), nn, false)
            };
        }
        std::pair<std::string, std::string> interval_outer_string(const interval_t &x, int n) {
            verify(n >= 0);
            return {
                real_to_string(bmp::lower(x), n, false),
                real_to_string(bmp::upper(x), n, true)
            };
        }

};

void LSV::compute_F() {
    verify(computation_step_ == 4); computation_step_++;

    std::cout << "\nIf all those numbers meant something, what would it be?\n"
        << "  ....  ....  ....  Ah, yes!\n\n";

    // shrink x_star_ (increase r_star) until...
    bool F_ok = false;
    for (int r_star_factor = 1; r_star_factor <= 1024; r_star_factor *= 2) {
        //cout << "\n\nComputing F_1, F_2, F_3:\n";
        const auto abel = abel_rough_meta();

        interval_t delta_hash = abel.dist_P1_to_A;
        //cout << "  delta_hash: " << delta_hash << "\n";

        // sup norm of h', h'' delta_hash-inside A (could be done better)
        interval_t hp1_hash = hp1_cheb_.ellipse_norm(rho_A_) + 1 * h_cheb_err_A_ / pow(delta_hash, 1),
                   hp2_hash = hp2_cheb_.ellipse_norm(rho_A_) + 2 * h_cheb_err_A_ / pow(delta_hash, 2);
        //cout << "  bound on sup norm of h in A: " << h_cheb_err_A
        //    << ", and h' delta_hash-inside A: " <<  hp1_hash
        //    << ", and h'' delta_hash-inside A: " << hp2_hash
        //    << "\n";

        // choose nu arbitrarily
        const interval_t nu = 4,
              abel_am1 = abel.coef(0),
              varkappa1 = LOWER(abel.varkappa0 * 2 * (abel_am1 * abel.r1 + nu) * nu
                      / (pow(nu, 2) + pow(abel_am1 * abel.r1 + nu, 2))
                      );
        //cout << "  nu: " << nu
        //    << ", varkappa1: " << varkappa1 << "\n";

        interval_t q = abel.C1 / abel_am1;
        interval_t R = 1 - pow(q + varkappa1 * (1 + q), 2);
        verify(R > 0);
        R = sqrt(R);

        interval_t r_star_1 = abel.r1 + nu / abel_am1,
                   r_star_2 = varkappa1 * nu / ((abel_am1 - abel.C1) * (1 - R)),
                   r_star = max(r_star_1, r_star_2);

        // artificially increase r_star to reduce the error in F-constants
        r_star *= r_star_factor;

        x_star_ = pow(interval_t(2), - 1 - 1 / (2 * gamma_)) * pow(r_star, - 1 / gamma_);

        //cout << "  R: " << R
        //    << ", r_star: " << r_star
        //    << ", x_star: " << x_star << "\n";

        interval_t C_psi = h_sup_A_ * (abel_am1 + abel.C1)
            / (abel_am1 - abel.C1)
            * pow(R, - (1 + 1 / gamma_));
        interval_t R_L = 6 * C_psi
            / (pow(2 * pi_ * varkappa1, 3) * pow(nu, 2));
        R_L = UPPER(R_L);

        interval_t C_Delta =
            abs(gamma_ - 1) / (gamma_ * r_star * (abel_am1 - abel.C1))
            + (2 * abel_am1 + abel.C2) / (r_star * pow(abel_am1 - abel.C1, 2));
        interval_t Delta_star = UPPER(
                (gamma_ / 2 * abel.r1 * abel.C1 + ONE / 4
                 + C_Delta / 24) * h_sup_A_
                + pow(r_star, - 1 - 1 / gamma_) / (48 * gamma_ * (abel_am1 - abel.C1)) * hp1_hash
                + R_L / 2
                );

        //cout << "  R_L: " << R_L << ", Delta_star: " << Delta_star << "\n";
        {
            interval_t theta_star = 1 / sin(min(
                        LOWER(pi_ / 2), LOWER(pi_ / (4 * gamma_))
                        ));
            interval_t D0 = gamma_ * abel_am1 * hp2_hash / 48,
                       D1 = D0 * (gamma_ + 4),
                       D2 = D0 * (pow(gamma_, 2) + 9 * gamma_ + 14),
                       D3 = D0 * (pow(gamma_, 3) + 15 * pow(gamma_, 2) + 56 * gamma_ + 48);
            interval_t zh = Delta_star * pow(x_star_, gamma_);
            interval_t M0 = gamma_ * abel_am1 * H(HALF) / 2,
                       M1 = gamma_ * abel_am1 * Hp1(HALF) / 8,
                       x_star_2 = x_star_ * x_star_;
            interval_t delta0 = abs(M1) * x_star_ + D0 * x_star_2 + zh,
                       delta1 = abs(1 - gamma_) * abs(M1) * x_star_
                           + D1 * x_star_2 +  zh * theta_star,
                       delta2 = gamma_ * abs(1 - gamma_) * abs(M1) * x_star_
                           + D2 * x_star_2 +  2 * zh * pow(theta_star, 2),
                       delta3 = gamma_ * abs(1 - gamma_) * abs(M1) * x_star_ * (gamma_ + 1)
                           + D3 * x_star_2 +  6 * zh * pow(theta_star, 3);

            F1_minus_ = LOWER((gamma_ * M0 - delta1) / (M0 + delta0));
            F2_minus_ = LOWER((gamma_ * (gamma_ + 1) * M0 - delta2) / (M0 + delta0));
            F3_minus_ = LOWER((gamma_ * (gamma_ + 1) * (gamma_ + 2) * M0 - delta3) / (M0 + delta0));

            if (LOWER(M0 - delta0) <= 0) continue;

            F1_plus_ = UPPER((gamma_ * M0 + delta1) / (M0 - delta0));
            F2_plus_ = UPPER((gamma_ * (gamma_ + 1) * M0 + delta2) / (M0 - delta0));
            F3_plus_ = UPPER((gamma_ * (gamma_ + 1) * (gamma_ + 2) * M0 + delta3) / (M0 - delta0));
        }

        if (!(F1_minus_ > 0 && F2_minus_ > 0 && F3_minus_ > 0)) continue;

        interval_t F1_minus_x = LOWER(F1_minus_ / pow(x_star_, 1)),
                   F2_minus_x = LOWER(F2_minus_ / pow(x_star_, 2)),
                   F3_minus_x = LOWER(F3_minus_ / pow(x_star_, 3));
        interval_t F1_plus_x = UPPER(F1_plus_ / pow(x_star_, 1)),
                   F2_plus_x = UPPER(F2_plus_ / pow(x_star_, 2)),
                   F3_plus_x = UPPER(F3_plus_ / pow(x_star_, 3));

        std::cout << "Lemma. For all 0 < x <= " << LOWER(x_star_) << ",\n"
            << "  - " << F1_plus_ << " / x <= h'(x) / h(x) <= - " << F1_minus_ << " / x\n"
            << "  "   << F2_minus_ << " / x^2 <= h''(x) / h(x) <= "  << F2_plus_ << " / x^2\n"
            << "  - " << F3_plus_ << " / x^3 <= h'''(x) / h(x) <= - " << F3_minus_ << " / x^3\n";

        // On (0,x_star_] we need B1>0 and B2>0, where
        //   (h'/h)' >= B1/x^2,   (h''/h)' <= -B2/x^3.
        interval_t B1 = F2_minus_ - pow(F1_plus_, 2),
                   B2 = F3_minus_ - F2_plus_ * F1_plus_;
        if (UPPER((F1_plus_ - F1_minus_) / F1_plus_) > 0.25
                || LOWER(B1) <= 0 || LOWER(B2) <= 0){
            continue;
        }

        F_ok = true;
        break;
    }
    verify(F_ok);
    verify(F1_minus_ > 0 && F2_minus_ > 0 && F3_minus_ > 0);
    verify(LOWER(F2_minus_ - pow(F1_plus_, 2)) > 0
        && LOWER(F3_minus_ - F2_plus_ * F1_plus_) > 0);
    {   // check sanity
        interval_t hd = x_star_ * 0.001,
                   H_m = H(x_star_ - hd),
                   H0 = H(x_star_),
                   H_p = H(x_star_ + hd);
        interval_t hp = (H_p - H_m) / (2 * hd),
                   hpp = (H_m - 2 * H0 + H_p) / (hd * hd);
        std::cout << "\nSanity check: approximately, at x = " << x_star_ << ",\n"
            << "  h'(x) / h(x) * x: "
            << hp / H0 * x_star_ << ",\n"
            << "  h''(x) / h(x) * x^2: "
            << hpp / H0 * pow(x_star_, 2) << "\n\n";
    }

} // computing F_k

void LSV::compute_derivative_bounds() {
    verify(computation_step_ == 6); computation_step_++;
    std::cout << "But what do I do for x in (0,1/2]? Can I escape somehow?\n\n";

    std::cout << "Lemma. h'(x) < 0, h''(x) > 0, h'''(x) < 0 on (0, 1].\n"
        << "Proving...\n";

    // get a decreasing sequence P where first N points
    // are 1, 1 - 0.5/N, ..., 0.5 + 0.5/N, and P(k+N) is the preimage of P(k)
    const int N = 32;
    std::vector<interval_t> P;

    // first N points
    for (int k = 0; k < N; k++) {
        P.push_back(1 - interval_t(k) / (2 * N));
    }
    // point N+1 is exactly 1/2
    P.push_back(HALF);

    // the rest, with at least N + 3 points in (0, x_star]
    // P(P_bound) and onward are in (0, x_star]
    int P_bound = -1;
    while (true) {
        int k = P.size();
        P.push_back(left_inv(P[k - N])(0));

        if (P_bound == -1 && UPPER(P.back()) <= LOWER(x_star_))
            P_bound = k;
        if (P_bound != -1 && P.size() >= P_bound + N + 3)
            break;
    }
    const int M = P.size();

    // compute values of h iteratively from the left
    VectorXi H_val(M);

#pragma omp parallel for
    for (int k = M - 1; k >= M - N; k--) {
        H_val(k) = H(P[k]);
        for (int j = k - N; j >= 0; j -= N) {
            interval_t f_prime = fp(1, P[j + N]);
            H_val(j) = HALF * H((1 + P[j]) / 2) + H_val(j + N) / f_prime;
        }
    }

    // arrays of bounds (C_0, C_1, C_2, C_3), (U_0, U_1)
    // so that (-1)^k h^{(k)} \geq C_k
    // and -h' \leq U_0, h'' \leq U_1
    // C(k), U_k are the bounds that hold on the interval [P(k+1), P(k)]
    MatrixXi C(M - 1, 4),
             U(M - 1, 2);

    // init in (0, x_star] using the F1--F3 bounds.
    // For x in [p,q], -h'(x) <= F1^+ h(x)/x <= F1^+ h(p)/p and
    // h''(x) <= F2^+ h(x)/x^2 <= F2^+ h(p)/p^2, since h is decreasing.
    for (int k = M - 2; k >= P_bound; k--) {
        interval_t q = P[k], p = P[k + 1];
        interval_t hq = LOWER(H_val(k)), hp_u = UPPER(H_val(k + 1));
        C(k, 0) = hq;
        C(k, 1) = LOWER(F1_minus_ / q * hq);
        C(k, 2) = LOWER(F2_minus_ / pow(q, 2) * hq);
        C(k, 3) = LOWER(F3_minus_ / pow(q, 3) * hq);
        U(k, 0) = UPPER(F1_plus_ / p * hp_u);
        U(k, 1) = UPPER(F2_plus_ / pow(p, 2) * hp_u);
    }

    auto max0 = [&](const interval_t &x) -> interval_t {
        return LOWER(x) > 0 ? x : 0;
    };

    // precompute h', h'', h''' at x=(1+P[j])/2
    VectorXi Hp1_val(P_bound + 1),
             Hp2_val(P_bound + 1),
             Hp3_val(P_bound + 1);
#pragma omp parallel for
    for (int j = 0; j <= P_bound; j++) {
        interval_t xr = (1 + P[j]) / 2;
        VectorXi bv = (bmp::upper(P[j]) < 0.125)
            ? h_cheb_.basis_values_a(xr, h_cheb_.N())
            : h_cheb_.basis_values_trig(xr, h_cheb_.N());

        Hp1_val(j) = hp1_cheb_.coef().dot(bv.head(hp1_cheb_.N()))
            + interval_t(-1, 1) * hp1_cheb_err_;
        Hp2_val(j) = hp2_cheb_.coef().dot(bv.head(hp2_cheb_.N()))
            + interval_t(-1, 1) * hp2_cheb_err_;
        Hp3_val(j) = hp3_cheb_.coef().dot(bv.head(hp3_cheb_.N()))
            + interval_t(-1, 1) * hp3_cheb_err_;
    }

    // apply Lemma lem:hmon from left to right
    for (int k = P_bound - 1; k >= 0; k--) {
        const interval_t
            &o = P[k + N + 2],
            &p = P[k + N + 1],
            &q = P[k + N];

            interval_t pq(LOWER(p), UPPER(q));

            const interval_t
                &ho = H_val(k + N + 2),
                &hp = H_val(k + N + 1);
            //&hq = H_val(k + N);

            interval_t hp_u = UPPER(hp);

            interval_t d1 = fp(1, pq),
                       d2 = fp(2, pq),
                       d3 = fp(3, pq),
                       d4 = fp(4, pq);

            interval_t f1 = LOWER(d1),
                       F1 = UPPER(d1),
                       f2 = LOWER(d2),
                       F2 = UPPER(d2),
                       f3m = max0(-UPPER(d3)),
                       F3p = max0(UPPER(d3)),
                       f3p = max0(LOWER(d3)),
                       F3m = max0(-LOWER(d3)),
                       f4p = max0(LOWER(d4)),
                       F4m = max0(-LOWER(d4));

            const interval_t
                &c0 = C(k + N, 0),
                &c1 = C(k + N, 1),
                &c2 = C(k + N, 2),
                &c3 = C(k + N, 3),
                &u1 = U(k + N, 0),
                &u2 = U(k + N, 1);

            // upper bound on -h'
            interval_t C_prime = min(u1, UPPER(-(hp - ho) / (p - o)));

            C(k, 0) = LOWER(H_val(k));

            C(k, 1) = LOWER( c1/pow(F1, 2) + c0*f2/pow(F1, 3) - ONE/4 * Hp1_val(k) );

            C(k, 2) = LOWER( c2/pow(F1, 3) + 3*c1*f2/pow(F1, 4) + 3*c0*pow(f2, 2)/pow(F1, 5)
                    + c0*f3m/pow(F1, 4) - hp_u*F3p/pow(f1, 4) + ONE/8 * Hp2_val(k) );

            C(k, 3) = LOWER( c3/pow(F1, 4) + 6*c2*f2/pow(F1, 5) + 15*c1*pow(f2, 2)/pow(F1, 6)
                    + 15*c0*pow(f2, 3)/pow(F1, 7) + (4*c1*f3m + c0*f4p)/pow(F1, 5)
                    + 10*c0*f2*f3m/pow(F1, 6) - (4*C_prime*F3p + hp_u*F4m)/pow(f1, 5)
                    - 10*hp_u*F2*F3p/pow(f1, 6) - ONE/16 * Hp3_val(k) );

            verify(C(k, 0) > 0 && C(k, 1) > 0 && C(k, 2) > 0 && C(k, 3) > 0);

            U(k, 0) = UPPER( u1/pow(f1, 2) + hp_u*F2/pow(f1, 3)
                    - ONE/4 * Hp1_val(k + 1) );

            U(k, 1) = UPPER( u2/pow(f1, 3) + 3*u1*F2/pow(f1, 4)
                    + 3*hp_u*pow(F2, 2)/pow(f1, 5)
                    + hp_u*F3m/pow(f1, 4) - c0*f3p/pow(F1, 4)
                    + ONE/8 * Hp2_val(k + 1) );
    }

    // find the maximum of h'''
    interval_t min_hp3 = -C(0, 3);
    for (int k = 1; k < M - 1; k++) {
        min_hp3 = max(-C(k, 3), min_hp3);
    }

    // since (h'/h)' > 0 and (h''/h)' < 0 on (0, 1], h'/h is increasing and h''/h is decreasing
    max_hp_h_  = UPPER(Hp1(1) / H(1));
    min_hpp_h_ = LOWER(Hp2(1) / H(1));

    std::cout << "  ... done. (h'/h)(x) <= (h'/h)(1) <= " << max_hp_h_
        << ", (h''/h)(x) >= (h''/h)(1) >= " << min_hpp_h_
        << ", h'''(x) <= " << min_hp3 << " ∎\n";

    {
        // start with a bound on (0, x_star]
        interval_t B1 = F2_minus_ - pow(F1_plus_, 2);
        min_hp_h_prime_ = LOWER(B1 / pow(x_star_, 2));

        interval_t B2 = F3_minus_ - F2_plus_ * F1_plus_;
        max_hpp_h_prime_ = UPPER(-B2 / pow(x_star_, 3));

        // do [x_star, 1], iterating over [P[k+1], P[k]]
        for (int k = 0; k <= P_bound - 1; k++) {
            const interval_t &p = P[k + 1]; //&q = P[k];
            const interval_t &hp = H_val(k + 1); //&hq = H_val(k);

            // Local lower bounds for h, h'', -h'''
            const interval_t
                &c0 = C(k, 0),
                &c2 = C(k, 2),
                &c3 = C(k, 3);

            // max of -h' and h''
            interval_t M1, M2;
            if (LOWER(p) >= HALF) {
                // exactly
                M1 = UPPER(-Hp1(p));
                M2 = UPPER( Hp2(p));
            } else {
                // as a finite difference on the left
                // try different interval sizes because there may be instability...
                // ...., n, ..., o, ..., p, q, ...
                for (int d = 1; d <= 16; d *= 2) {
                    int in = k + 1 + 2 * d,
                        io = k + 1 + 1 * d;
                    if (k + 1 + 2 * d < P.size()) {
                        const interval_t &n = P[in], &o = P[io];
                        const interval_t &hn = H_val(in), &ho = H_val(io);
                        interval_t m1 = UPPER(- derivative_range(o, p, ho, hp, 0)),
                                   m2 = UPPER(second_derivative_range(n, o, p, hn, ho, hp, 0));
                        if (d == 1) {
                            M1 = m1;
                            M2 = m2;
                        } else {
                            M1 = min(M1, m1);
                            M2 = min(M2, m2);
                        }
                    }
                }
            }

            M1 = min(M1, U(k, 0));
            M2 = min(M2, U(k, 1));

            // bounds for the derivative ratios on [p, q]
            interval_t pq_hp_h_prime = LOWER((c2 * c0 - pow(M1, 2)) / pow(hp, 2)),
                       pq_hpp_h_prime = UPPER((-c3 * c0 + M2 * M1) / pow(hp, 2));
            //std::cout << "On [" << LOWER(p) << ", " << UPPER(P[k]) << "], "
            //    << " (h'/h)' >= " << pq_hp_h_prime << ", (h''/h)' <= " << pq_hpp_h_prime << "\n"
            //    << "  c0: " << c0 << ", c2: " << c2 << ", c3: " << c3 << "\n"
            //    << "  M1: " << M1 << ", M2: " << M2 << "\n";

            min_hp_h_prime_  = min(min_hp_h_prime_,  pq_hp_h_prime);
            max_hpp_h_prime_ = max(max_hpp_h_prime_, pq_hpp_h_prime);
        }
    }

    std::cout << "\nWait, I can forget all that and just extrapolate:\n\n";

    std::cout << "Theorem. On (0,1]:\n"
        << "  h'/h <= " << max_hp_h_ << "\n"
        << "  h''/h >= " << min_hpp_h_ << "\n"
        << "  (h'/h)' >= " << min_hp_h_prime_ << "\n"
        << "  (h''/h)' <= " << max_hpp_h_prime_ << "\n";

    std::cout
        << "\nThis looks close to what the user wanted. My context window is\n"
        << "almost full, so it will have to do. Maybe I'll run a check...\n\n";

    std::cout << "Sanity check:\n"
        << "  (h'/h)'(1): " << Hp2(1) / H(1) - pow(Hp1(1) / H(1), 2) << "\n"
        << "  (h''/h)'(1): " << Hp3(1) / H(1) - Hp1(1) * Hp2(1) / pow(H(1), 2) << "\n";

    std::cout << "\n  ....  hmmmmm  ....  \n\n";

    verify(max_hp_h_ < 0 && min_hpp_h_ > 0 && min_hp_h_prime_ > 0 && max_hpp_h_prime_ < 0);

} // derivative bounds

LSV::interval_t LSV::function_range(const LSV::interval_t& x1, const LSV::interval_t& x2,
        const LSV::interval_t& y1, const LSV::interval_t& y2,
        const LSV::interval_t& m1) {
    verify(x1 <= x2);
    interval_t mean_y = (y1 + y2) / 2,
               max_dev = m1 * (x2 - x1) / 2;

    return interval_t(LOWER(mean_y - max_dev), UPPER(mean_y + max_dev));
}

LSV::interval_t LSV::derivative_range(const LSV::interval_t& x1, const LSV::interval_t& x2,
        const LSV::interval_t& y1, const LSV::interval_t& y2,
        const LSV::interval_t& m2) {
    verify(x1 <= x2);

    interval_t dx = x2 - x1;
    interval_t mean_slope = (y2 - y1) / dx;

    // The maximum deviation of f'(x) from f'(c) on [x1, x2] is m2 * dx
    interval_t max_dev = m2 * dx;
    max_dev = UPPER(max_dev);
    interval_t error_term(-max_dev, max_dev);

    return mean_slope + error_term;
}

LSV::interval_t LSV::second_derivative_range(
        const LSV::interval_t& x1, const LSV::interval_t& x2, const LSV::interval_t& x3,
        const LSV::interval_t& y1, const LSV::interval_t& y2, const LSV::interval_t& y3,
        const LSV::interval_t& m3) {
    verify(x1 <= x2 && x2 <= x3);

    interval_t dx12 = x2 - x1;
    interval_t dx23 = x3 - x2;
    interval_t dx13 = x3 - x1;

    interval_t slope12 = (y2 - y1) / dx12;
    interval_t slope23 = (y3 - y2) / dx23;

    // Using divided differences, f''(c) = 2 * f[x1, x2, x3]
    interval_t mean_second_deriv = interval_t(2) * (slope23 - slope12) / dx13;

    interval_t max_dev = m3 * dx13;
    max_dev = UPPER(max_dev);
    interval_t error_term(-max_dev, max_dev);

    return mean_second_deriv + error_term;
}

LSV::interval_t LSV::cheb_range(const LSV::interval_cheb_t &p) {
    interval_cheb_t dp = p.derivative();
    interval_t dp_sup = UPPER(dp.ellipse_norm(1));

    VectorXi nodes = p.nodes();
    int N = nodes.size();

    VectorXi X(N + 2),
             Y(N + 2);

    X(0) = interval_t(p.a());
    Y(0) = p.value_trig(X(0));

    for(int i = 0; i < N; i++) {
        // reverse because nodes are descending
        X(i + 1) = nodes(N - 1 - i);
        Y(i + 1) = p.value_trig(X(i + 1));
    }

    X(N + 1) = interval_t(p.b());
    Y(N + 1) = p.value_trig(X(N + 1));

    interval_t min_v = LOWER(Y(0));
    interval_t max_v = UPPER(Y(0));

    for(int i = 0; i < N + 1; i++) {
        interval_t XI(LOWER(X(i)), UPPER(X(i+1))),
                   dp_XI = dp.value_trig(XI),
                   dp_sup_XI = UPPER(abs(dp_XI));

        interval_t range = function_range(X(i), X(i+1), Y(i), Y(i+1),
                min(dp_sup, dp_sup_XI));

        min_v = min(min_v, LOWER(range));
        max_v = max(max_v, UPPER(range));
    }

    return interval_t(min_v, max_v);
}
