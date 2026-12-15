"use strict";

var lsv_cpp;
var orders = [];

self.Module = {
    'print': function(text) {
        self.postMessage({
            type: 'stdout',
            text: text
        });
    },
    'onRuntimeInitialized': function() {
        lsv_cpp = new Module.LSV();

        runOrders();
    }
};

onmessage = function(e) {
    orders.push(e.data);
}

function runOrders() {
    if (orders.length > 0) {
        let e = orders.shift();

        if (e.type === 'compute-bounds') {
            lsv_cpp.set_alpha(e.alpha_num, e.alpha_den);
            lsv_cpp.compute_L();
            lsv_cpp.compute_h_meta();
            lsv_cpp.compute_h_cheb();
            lsv_cpp.compute_F();
            lsv_cpp.compute_derivative_signs_right();
            lsv_cpp.compute_derivative_bounds();
            lsv_cpp.compute_tau();
            lsv_cpp.compute_lambda();

            let cheb_coefs = [];
            let N = Number(lsv_cpp.oracle("N"));
            for (let j = 0; j < N; j++) {
                cheb_coefs.push(lsv_cpp.oracle("c_" + j));
            }

            postMessage({
                type:               'bounds',
                gamma:              lsv_cpp.oracle("gamma"),
                gamma_minus:        lsv_cpp.oracle("gamma-"),
                gamma_plus:         lsv_cpp.oracle("gamma+"),
                alpha:              lsv_cpp.oracle("alpha"),
                alpha_minus:        lsv_cpp.oracle("alpha-"),
                alpha_plus:         lsv_cpp.oracle("alpha+"),
                max_hp_h:           lsv_cpp.oracle("max_hp_h"),
                min_hpp_h:          lsv_cpp.oracle("min_hpp_h"),
                min_hp_h_prime:     lsv_cpp.oracle("min_hp_h_prime"),
                max_hpp_h_prime:    lsv_cpp.oracle("max_hpp_h_prime"),
                tau_minus:          lsv_cpp.oracle("tau-"),
                tau_plus:           lsv_cpp.oracle("tau+"),
                lambda_minus:       lsv_cpp.oracle("lambda-"),
                lambda_plus:        lsv_cpp.oracle("lambda+"),
                N:                  lsv_cpp.oracle("N"),
                rho_A:              lsv_cpp.oracle("rho_A"),
                ellipse_a:          lsv_cpp.oracle("ellipse_a"),
                ellipse_b:          lsv_cpp.oracle("ellipse_b"),
                h_cheb_err:         lsv_cpp.oracle("h_cheb_err"),
                cheb_coefs:         cheb_coefs
            });
        } else {
            console.log('worker: unknown order ', e);
        }
    }

    setTimeout(runOrders, 1000);
}

importScripts('lsv-cpp.js');
