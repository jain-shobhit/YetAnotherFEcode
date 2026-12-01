function T = sens_case_table()
%SENS_CASE_TABLE Cases of the 2D sensitivity campaign (V5, 45 deg, 100 us).
%
%   T = SENS_CASE_TABLE() returns a struct array, one entry per case:
%     name        folder name under results/Sens2D_V5/
%     k_mult      contact stiffness as a multiple of max(diag K)
%     beta_tag    'b16' | 'b150' | 'b1000' | 'b3D'
%     beta        Rayleigh beta [s] given by the anchors below (informative)
%     Q_freq, Q   Rayleigh anchors as given to the runs
%     impulse_g   shock amplitude [g]
%     is_ref      true for the case that already exists in the B15 campaign
%
% Full grid over k_mult x beta x amplitude, plus the whole 3D damping law at
% k_mult 0.5 (the 3D-equivalent contact stiffness: same k_c / K_ii at the
% contact nodes as the TDK model, see the notes in the campaign driver).
%
%   k_mult  10, 2, 0.5, 0.05      k_c / K_ii of the contact nodes 60, 12, 3, 0.3
%   beta    1.6e-11, 1.5e-10, 1e-9 Q = 1000 at 5 kHz fixed
%   shock   1e5, 3e5 g, 1 us half-sine, 45 deg
%   extra   3D law (Q 5 at 7 kHz, Q 200 at 50 MHz) at k_mult 0.5, both shocks
    k_list = [10, 2, 0.5, 0.05];
    laws = { 'b16',   [5e3 1e9], [1000 10]
             'b150',  [5e3 1e8], [1000 10.6125]
             'b1000', [5e3 1e8], [1000 1.5916] };
    A_list = [1e5, 3e5];

    T = struct('name', {}, 'k_mult', {}, 'beta_tag', {}, 'beta', {}, ...
               'Q_freq', {}, 'Q', {}, 'impulse_g', {}, 'is_ref', {});
    for k = k_list
        for l = 1:size(laws, 1)
            for A = A_list
                T(end+1) = make(k, laws{l, 1}, laws{l, 2}, laws{l, 3}, A); %#ok<AGROW>
            end
        end
    end
    for A = A_list
        T(end+1) = make(0.5, 'b3D', [7e3 5e7], [5 200], A); %#ok<AGROW>
    end
end

function c = make(k, tag, qf, q, A)
    w = 2*pi*qf(:); z = 1 ./ (2*q(:));
    ab = [1 ./ (2*w), w/2] \ z;
    c = struct('name', sprintf('k%g_%s_A%d', k, tag, round(A / 1e3)), 'k_mult', k, ...
        'beta_tag', tag, 'beta', ab(2), 'Q_freq', qf, 'Q', q, 'impulse_g', A, ...
        'is_ref', k == 10 && strcmp(tag, 'b150') && A == 1e5);
end
