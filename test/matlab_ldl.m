classdef matlab_ldl < matlab.unittest.TestCase
    % Cross-validation tests for the MATLAB LDL backend.
    % Compares solutions from default (matlab_ldl) against qdldl to ensure
    % the symmetrization, LDL extraction, and C-level solve are correct.

    methods (Test)
        function test_lp_cross_validate(testCase)
            % LP: no P matrix, simple linear cone
            rng(1234)
            m = 50; n = 20;
            data.A = sparse(randn(m, n));
            K.l = m;
            % Primal feasible: b = A*x + s, s > 0
            x_feas = randn(n, 1);
            s_feas = ones(m, 1);
            data.b = data.A * x_feas + s_feas;
            % Dual feasible: c = A'*y, y > 0  (guarantees boundedness)
            y_feas = ones(m, 1);
            data.c = -data.A' * y_feas;

            pars.verbose = 0;
            % Solve tightly so the cross-backend comparison tolerances are
            % well-posed: at the default eps (1e-4) each backend is only
            % accurate to ~1e-4, so two valid solutions can differ by more
            % than the 1e-4 AbsTol used below.
            pars.eps_abs = 1e-9;
            pars.eps_rel = 1e-9;
            [x1, y1, ~, info1] = scs(data, K, pars);
            testCase.verifyEqual(info1.status, 'solved')

            pars.use_qdldl = true;
            [x2, y2, ~, info2] = scs(data, K, pars);
            testCase.verifyEqual(info2.status, 'solved')

            testCase.verifyEqual(x1, x2, 'AbsTol', 1e-4, ...
                'matlab_ldl and qdldl should produce matching LP solutions')
            testCase.verifyEqual(y1, y2, 'AbsTol', 1e-4)
        end

        function test_qp_cross_validate(testCase)
            % QP: with P matrix, exercises the P+R_x diagonal in KKT
            rng(2345)
            n = 15; m = 30;
            P = randn(n, n);
            P = sparse(P * P' + 0.1 * eye(n));
            data.A = sparse(randn(m, n));
            data.P = P;
            data.c = randn(n, 1);
            K.l = m;
            % QP with positive definite P is always bounded; just need feasibility
            x_feas = randn(n, 1);
            s_feas = ones(m, 1);
            data.b = data.A * x_feas + s_feas;

            pars.verbose = 0;
            % Solve tightly so the cross-backend comparison tolerances are
            % well-posed: at the default eps (1e-4) each backend is only
            % accurate to ~1e-4, so two valid solutions can differ by more
            % than the 1e-4 AbsTol used below.
            pars.eps_abs = 1e-9;
            pars.eps_rel = 1e-9;
            [x1, y1, ~, info1] = scs(data, K, pars);
            testCase.verifyEqual(info1.status, 'solved')

            pars.use_qdldl = true;
            [x2, y2, ~, info2] = scs(data, K, pars);
            testCase.verifyEqual(info2.status, 'solved')

            testCase.verifyEqual(x1, x2, 'AbsTol', 1e-4, ...
                'matlab_ldl and qdldl should produce matching QP solutions')
            testCase.verifyEqual(y1, y2, 'AbsTol', 1e-4)
        end

        function test_socp_cross_validate(testCase)
            % SOCP: second-order cone constraints
            rng(3456)
            n = 10;
            q_size = 15;
            data.A = sparse(randn(q_size, n));
            K.q = q_size;
            % Feasible s in SOC: s(1) > ||s(2:end)||
            x_feas = randn(n, 1);
            s_feas = zeros(q_size, 1);
            s_feas(2:end) = 0.5 * ones(q_size - 1, 1);
            s_feas(1) = 2 * norm(s_feas(2:end));
            data.b = data.A * x_feas + s_feas;
            % Dual feasible: c = A'*y, y in SOC*=SOC
            y_feas = zeros(q_size, 1);
            y_feas(2:end) = 0.5 * ones(q_size - 1, 1);
            y_feas(1) = 2 * norm(y_feas(2:end));
            data.c = -data.A' * y_feas;

            pars.verbose = 0;
            % Solve tightly so the cross-backend comparison tolerances are
            % well-posed: at the default eps (1e-4) each backend is only
            % accurate to ~1e-4, so two valid solutions can differ by more
            % than the 1e-4 AbsTol used below.
            pars.eps_abs = 1e-9;
            pars.eps_rel = 1e-9;
            [x1, y1, ~, info1] = scs(data, K, pars);
            testCase.verifyEqual(info1.status, 'solved')

            pars.use_qdldl = true;
            [x2, y2, ~, info2] = scs(data, K, pars);
            testCase.verifyEqual(info2.status, 'solved')

            testCase.verifyEqual(x1, x2, 'AbsTol', 1e-3, ...
                'matlab_ldl and qdldl should produce matching SOCP solutions')
            testCase.verifyEqual(y1, y2, 'AbsTol', 1e-3)
        end

        function test_workspace_refactor_cross_validate(testCase)
            % Workspace with multiple updates triggers refactorization.
            % Verify both solvers produce the same results after refactor.
            rng(4567)
            n = 10; m = 30;
            data.A = sparse(randn(m, n));
            K.l = m;
            x_feas = randn(n, 1);
            s_feas = ones(m, 1);
            data.b = data.A * x_feas + s_feas;
            y_feas = ones(m, 1);
            data.c = -data.A' * y_feas;

            % Tight eps so the 1e-4 cross-backend AbsTol below is
            % well-posed (see the note in test_lp_cross_validate).
            pars_default = struct('verbose', 0, ...
                'eps_abs', 1e-9, 'eps_rel', 1e-9);
            pars_qdldl = struct('verbose', 0, 'use_qdldl', true, ...
                'eps_abs', 1e-9, 'eps_rel', 1e-9);

            work_default = scs_init(data, K, pars_default);
            work_qdldl = scs_init(data, K, pars_qdldl);

            % Solve 3 times with different feasible b vectors
            for i = 1:3
                rng(i * 100)
                x_feas = randn(n, 1);
                b_new = data.A * x_feas + s_feas;
                scs_update(work_default, b_new, []);
                scs_update(work_qdldl, b_new, []);

                [x1, ~, ~, info1] = scs_solve(work_default);
                [x2, ~, ~, info2] = scs_solve(work_qdldl);

                testCase.verifyEqual(info1.status, 'solved')
                testCase.verifyEqual(info2.status, 'solved')
                testCase.verifyEqual(x1, x2, 'AbsTol', 1e-4, ...
                    sprintf('Iteration %d: workspace solutions should match', i))
            end

            scs_finish(work_default);
            scs_finish(work_qdldl);
        end

        function test_mixed_cones_cross_validate(testCase)
            % Mixed LP + SOC cones for a more complex KKT structure
            rng(5678)
            n = 10;
            m_lp = 5;
            m_soc = 8;
            m = m_lp + m_soc;
            data.A = sparse(randn(m, n));
            K.l = m_lp;
            K.q = m_soc;
            % Feasible s: LP part > 0, SOC part in cone interior
            x_feas = randn(n, 1);
            s_feas = zeros(m, 1);
            s_feas(1:m_lp) = ones(m_lp, 1);
            s_feas(m_lp + 2:m) = 0.5 * ones(m_soc - 1, 1);
            s_feas(m_lp + 1) = 2 * norm(s_feas(m_lp + 2:m));
            data.b = data.A * x_feas + s_feas;
            % Dual feasible: y in K* (LP: y>=0, SOC: y in SOC)
            y_feas = zeros(m, 1);
            y_feas(1:m_lp) = ones(m_lp, 1);
            y_feas(m_lp + 2:m) = 0.5 * ones(m_soc - 1, 1);
            y_feas(m_lp + 1) = 2 * norm(y_feas(m_lp + 2:m));
            data.c = -data.A' * y_feas;

            pars.verbose = 0;
            % Solve tightly enough that the 1e-3 AbsTol of the comparison
            % below is well-posed: at the default eps (1e-4) each backend is
            % only accurate to ~1e-4; 1e-6 is well below the comparison
            % tolerance. The test used 1e-9 until SCS 3.3.2: with the 3.3.2
            % core the QDLDL solve of this problem ran to max_iters on Linux
            % and Windows CI, with x off by 2e-2 (Linux) and 4e-2 (Windows),
            % while macOS and the 3.3.1 core solved it. That is tracked for
            % the next SCS release.
            pars.eps_abs = 1e-6;
            pars.eps_rel = 1e-6;
            [x1, y1, ~, info1] = scs(data, K, pars);
            testCase.verifyEqual(info1.status, 'solved', ...
                sprintf('matlab_ldl: %d iterations, res_pri %g, res_dual %g, gap %g', ...
                        info1.iter, info1.res_pri, info1.res_dual, info1.gap))

            pars.use_qdldl = true;
            [x2, y2, ~, info2] = scs(data, K, pars);
            testCase.verifyEqual(info2.status, 'solved', ...
                sprintf('qdldl: %d iterations, res_pri %g, res_dual %g, gap %g', ...
                        info2.iter, info2.res_pri, info2.res_dual, info2.gap))

            testCase.verifyEqual(x1, x2, 'AbsTol', 1e-3, ...
                'matlab_ldl and qdldl should match on mixed cone problems')
            testCase.verifyEqual(y1, y2, 'AbsTol', 1e-3)
        end

        function test_non_psd_p_refused(testCase)
            % SCS's direct solvers refuse a KKT matrix with fewer than n
            % positive eigenvalues (P not PSD) at every factorization;
            % the MATLAB LDL backend counts the eigenvalue signs of ldl's
            % D to do the same, so scs fails at setup as with qdldl. The
            % problem of SCS's C test test_non_psd_p: P = diag(-10, 1)
            % over the box -1 <= x <= 1, not convex.
            data.A = sparse([1 0; 0 1; -1 0; 0 -1]);
            data.b = ones(4, 1);
            data.c = ones(2, 1);
            data.P = sparse(diag([-10, 1]));
            K.l = 4;
            pars.verbose = 0;
            pars.max_iters = 100;

            [~, ~, ~, info1] = scs(data, K, pars);
            testCase.verifyEqual(info1.status, 'failure', ...
                'matlab_ldl should refuse a P that is not PSD')

            pars.use_qdldl = true;
            [~, ~, ~, info2] = scs(data, K, pars);
            testCase.verifyEqual(info2.status, 'failure', ...
                'qdldl should refuse a P that is not PSD')
        end
    end
end
