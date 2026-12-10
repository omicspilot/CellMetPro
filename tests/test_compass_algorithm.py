"""Numerical tests of the COMPASS algorithm against hand-computed optima.

Toy model (``simple_model`` in conftest)::

    EX_A: A <- (uptake <= 10)     R1: A -> B  (gene1)
    EX_C: C ->                    R2: B -> C  (gene2 and gene3)
                                  R3: A -> C  (gene1 or gene4)

Every route moves the same flux v from EX_A to EX_C, so the COMPASS score of a
route forced to carry ``0.95 x 10 = 9.5`` is ``9.5 x (sum of penalties on the
route)``, with exchanges (no GPR) at penalty 1.
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import pytest

from cellmetpro.core.compass import CompassConfig, CompassScorer

BETA_FLUX = 0.95 * 10.0


def penalty(expr: float) -> float:
    """Reference COMPASS penalty for a reaction expression value."""
    return float(1.0 / (1.0 + np.log2(expr + 1.0)))


@pytest.fixture
def expr():
    """Two cells with distinct, hand-picked linear-scale expression."""
    return pd.DataFrame(
        {"c1": [3.0, 7.0, 1.0, 15.0], "c2": [0.0, 31.0, 31.0, 0.0]},
        index=["GENE1", "GENE2", "GENE3", "GENE4"],
    )


def scorer_for(model, expr, **kwargs) -> CompassScorer:
    return CompassScorer(model, expr, CompassConfig(show_progress=False, **kwargs))


class TestPenalties:
    def test_formula_and_gpr_logic(self, simple_model, expr):
        p = scorer_for(simple_model, expr).compute_reaction_penalties()

        # c1: R1 = gene1 = 3; R2 = min(7, 1) = 1; R3 = 3 + 15 = 18
        assert p.loc["R1", "c1"] == pytest.approx(penalty(3))
        assert p.loc["R2", "c1"] == pytest.approx(penalty(1))
        assert p.loc["R3", "c1"] == pytest.approx(penalty(18))
        # c2: zero expression -> maximum penalty
        assert p.loc["R1", "c2"] == pytest.approx(1.0)
        # No GPR (exchanges) -> maximum penalty, not free
        assert (p.loc[["EX_A", "EX_C"]] == 1.0).all().all()

    def test_penalties_are_absolute_not_dataset_relative(self, simple_model, expr):
        both = scorer_for(simple_model, expr).compute_reaction_penalties()
        alone = scorer_for(simple_model, expr[["c1"]]).compute_reaction_penalties()
        pd.testing.assert_series_equal(both["c1"], alone["c1"])

    def test_missing_gene_and_vs_or(self, simple_model, expr):
        """Missing AND subunit -> penalty 1; missing OR isozyme is ignored."""
        partial = expr.drop(index=["GENE3", "GENE4"])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)  # 50% match rate
            p = scorer_for(simple_model, partial).compute_reaction_penalties()

        assert p.loc["R2", "c1"] == pytest.approx(1.0)  # gene2 AND (missing)
        assert p.loc["R3", "c1"] == pytest.approx(penalty(3))  # gene1 OR (missing)

    def test_or_counts_one_gene_once(self):
        """Transcripts of one gene (Recon3D 26_AT1 or 26_AT2) are not summed twice."""
        from cellmetpro.core.compass import OR_FUNCTIONS, ParsedGPR

        expr = np.array([[3.0], [5.0]])
        gene_to_idx = {"26_AT1": 0, "26_AT2": 0, "27_AT1": 1}
        rule = ParsedGPR("26_AT1 or 26_AT2 or 27_AT1")
        value = rule.evaluate(expr, gene_to_idx, np.min, OR_FUNCTIONS["sum"])
        assert value[0] == 8.0

    def test_smoothing_blends_neighbor_expression(self, simple_model, expr):
        lam = 0.4
        p = scorer_for(
            simple_model, expr, lambda_penalty=lam, n_neighbors=1
        ).compute_reaction_penalties()
        # With two cells, each cell's only neighbor is the other one
        expected = (1 - lam) * penalty(3) + lam / (1 + np.log2(0 + 1))
        assert p.loc["R1", "c1"] == pytest.approx(expected)


class TestScores:
    def test_scores_match_lp_optimum(self, simple_model, expr):
        result = scorer_for(simple_model, expr).score()
        s, p = result.reaction_scores, result.reaction_penalties

        for cell in expr.columns:
            via_r1_r2 = BETA_FLUX * (2 + p.loc["R1", cell] + p.loc["R2", cell])
            via_r3 = BETA_FLUX * (2 + p.loc["R3", cell])
            assert s.loc["R1", cell] == pytest.approx(via_r1_r2)
            assert s.loc["R2", cell] == pytest.approx(via_r1_r2)
            assert s.loc["R3", cell] == pytest.approx(via_r3)

    def test_scores_are_not_raw_penalties(self, simple_model, expr):
        """Regression: the LP silently never ran and penalties were returned."""
        result = scorer_for(simple_model, expr).score()
        assert result.reaction_scores.loc["R1", "c1"] > 2 * BETA_FLUX

    def test_irreversible_reactions_have_no_reverse_row(self, simple_model, expr):
        scores = scorer_for(simple_model, expr).optimize_reactions()
        assert list(scores.index) == ["R1", "R2", "R3"]

    def test_reversible_reaction_scored_in_both_directions(self, simple_model, expr):
        model = simple_model.copy()
        model.reactions.R3.bounds = (-1000, 1000)
        model.reactions.R2.bounds = (0, 0)  # break the A -> B -> C -> A cycle
        model.reactions.EX_A.bounds = (-10, 10)
        model.reactions.EX_C.bounds = (-10, 1000)

        result = scorer_for(model, expr).score()
        s, p = result.reaction_scores, result.reaction_penalties

        assert "R3_neg" in s.index
        # Reverse route: C uptake -> R3 reverse -> A secretion
        expected = BETA_FLUX * (2 + p.loc["R3", "c1"])
        assert s.loc["R3_neg", "c1"] == pytest.approx(expected)

    def test_reverse_only_reaction(self, simple_model, expr):
        """ub < 0: no forward row, and the reverse max flux is not abs(max)."""
        model = simple_model.copy()
        model.reactions.R3.bounds = (-1000, -1)
        model.reactions.R2.bounds = (0, 0)  # break the A -> B -> C -> A cycle
        model.reactions.EX_A.bounds = (-10, 10)
        model.reactions.EX_C.bounds = (-10, 1000)

        scorer = scorer_for(model, expr)
        scores = scorer.optimize_reactions()

        assert "R3" not in scores.index
        assert scorer._max_flux_cache["R3_neg"] == pytest.approx(10.0)

    def test_exchange_limit_applied(self, simple_model, expr):
        scorer = scorer_for(simple_model, expr, exchange_limit=5.0)
        scorer.optimize_reactions()
        assert scorer._max_flux_cache["R1"] == pytest.approx(5.0)

    def test_exchange_scores(self, simple_model, expr):
        result = scorer_for(simple_model, expr).score(compute_exchange=True)
        up, sec, p = (
            result.uptake_scores,
            result.secretion_scores,
            result.reaction_penalties,
        )
        assert up is not None and sec is not None

        cheapest = min(p.loc["R1", "c1"] + p.loc["R2", "c1"], p.loc["R3", "c1"])
        expected = BETA_FLUX * (2 + cheapest)
        assert up.loc["A", "c1"] == pytest.approx(expected)
        assert sec.loc["C", "c1"] == pytest.approx(expected)
        # Directions forbidden by the bounds are NaN, not 0
        assert np.isnan(sec.loc["A", "c1"])
        assert np.isnan(up.loc["C", "c1"])


class TestInputValidation:
    def test_negative_expression_rejected(self, simple_model, expr):
        with pytest.raises(ValueError, match="negative"):
            scorer_for(simple_model, expr - 5)

    def test_log_transformed_input_warns(self, simple_model, expr):
        with pytest.warns(UserWarning, match="log-transformed"):
            scorer_for(simple_model, np.log1p(expr))

    def test_low_gene_match_warns(self, simple_model, expr):
        renamed = expr.rename(index=lambda g: f"ENSG_{g}")
        scorer = scorer_for(simple_model, renamed)
        with pytest.warns(UserWarning, match="0/4 model GPR genes"):
            scorer.compute_reaction_penalties()

    def test_invalid_config(self):
        with pytest.raises(ValueError, match="beta"):
            CompassConfig(beta=0)
        with pytest.raises(ValueError, match="lambda"):
            CompassConfig(lambda_penalty=1.5)


class TestGeneIdentifiers:
    @pytest.fixture
    def ensembl_model(self, simple_model):
        """Model whose GPRs use Ensembl-like IDs, symbols in name / annotation."""
        import cobra

        model = cobra.Model("ens")
        for rxn in simple_model.reactions:
            new = rxn.copy()
            rule = rxn.gene_reaction_rule
            for i in range(4, 0, -1):
                rule = rule.replace(f"gene{i}", f"ENSG{i:04d}")
            new.gene_reaction_rule = rule
            model.add_reactions([new])
        for gene in model.genes:
            i = int(gene.id[-4:])
            gene.name = f"GENE{i}"
            gene.annotation["ncbigene"] = str(100 + i)
        return model

    def test_auto_matches_symbols_via_name(self, ensembl_model, expr):
        scorer = scorer_for(ensembl_model, expr)
        assert scorer.gene_id_source == "name"
        p = scorer.compute_reaction_penalties()
        assert p.loc["R1", "c1"] == pytest.approx(penalty(3))

    def test_auto_matches_entrez_via_annotation(self, ensembl_model, expr):
        entrez = expr.rename(index=lambda g: str(100 + int(g[-1])))
        scorer = scorer_for(ensembl_model, entrez)
        assert scorer.gene_id_source == "ncbigene"
        p = scorer.compute_reaction_penalties()
        assert p.loc["R3", "c1"] == pytest.approx(penalty(18))

    def test_explicit_source(self, ensembl_model, expr):
        scorer = scorer_for(ensembl_model, expr, gene_id_source="id")
        with pytest.warns(UserWarning, match="0/4 model GPR genes"):
            scorer.compute_reaction_penalties()

    @staticmethod
    def _many_gene_model(n: int = 25):
        import cobra

        model = cobra.Model("mouse_like")
        a = cobra.Metabolite("a")
        for i in range(n):
            rxn = cobra.Reaction(f"R{i}", lower_bound=0, upper_bound=10)
            rxn.add_metabolites({a: -1})
            rxn.gene_reaction_rule = f"Gene{i}"  # mouse-style capitalisation
            model.add_reactions([rxn])
        return model

    def test_case_only_matches_warn(self):
        model = self._many_gene_model()
        human_like = pd.DataFrame(
            {"c1": np.ones(25)}, index=[f"GENE{i}" for i in range(25)]
        )
        with pytest.warns(UserWarning, match="only in letter case"):
            scorer_for(model, human_like)

    def test_exact_matches_do_not_warn(self):
        model = self._many_gene_model()
        same = pd.DataFrame({"c1": np.ones(25)}, index=[f"Gene{i}" for i in range(25)])
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            scorer_for(model, same)


class TestSolverSelection:
    def test_auto_prefers_highs(self, monkeypatch):
        import optlang

        from cellmetpro.core.compass import resolve_solver

        monkeypatch.setitem(optlang.available_solvers, "HIGHS", True)
        assert resolve_solver("auto") == "hybrid"
        assert resolve_solver("highs") == "hybrid"
        assert resolve_solver("GLPK") == "glpk"

    def test_auto_falls_back_to_glpk(self, monkeypatch, caplog):
        import optlang

        from cellmetpro.core.compass import resolve_solver

        monkeypatch.setitem(optlang.available_solvers, "HIGHS", False)
        assert resolve_solver("auto") == "glpk"
        assert "HiGHS not available" in caplog.text

    def test_unavailable_solver_rejected(self, monkeypatch):
        import optlang

        from cellmetpro.core.compass import resolve_solver

        monkeypatch.setitem(optlang.available_solvers, "CPLEX", False)
        with pytest.raises(ValueError, match="not installed"):
            resolve_solver("cplex")
        with pytest.raises(ValueError, match="not installed"):
            resolve_solver("nonsense")

    @pytest.mark.parametrize("solver", ["glpk", "highs"])
    def test_scores_do_not_depend_on_solver(self, simple_model, expr, solver):
        import optlang

        if solver == "highs" and not optlang.available_solvers.get("HIGHS"):
            pytest.skip("HiGHS not installed")
        scorer = scorer_for(simple_model, expr, solver=solver)
        scores = scorer.optimize_reactions()
        p = scorer.compute_reaction_penalties()
        expected = BETA_FLUX * (p.loc["EX_A", "c1"] + p.loc["R3", "c1"] + 1.0)
        assert scores.loc["R3", "c1"] == pytest.approx(expected, rel=1e-6)

    def test_result_records_resolved_solver(self, simple_model, expr):
        scorer = scorer_for(simple_model, expr, solver="glpk")
        assert scorer.score().config.solver == "glpk"


class TestReactionSelection:
    @pytest.fixture
    def model(self, simple_model):
        simple_model.reactions.R1.subsystem = "Glycolysis"
        simple_model.reactions.R2.subsystem = "Glycolysis"
        simple_model.reactions.R3.subsystem = "Shunt"
        return simple_model

    def test_default_scores_everything(self, model, expr):
        scores = scorer_for(model, expr).optimize_reactions()
        assert {"R1", "R2", "R3"} <= set(scores.index)

    def test_select_subsystems(self, model, expr):
        scores = scorer_for(
            model, expr, select_subsystems=["glycolysis"]
        ).optimize_reactions()
        assert set(scores.index) == {"R1", "R2"}

    def test_select_reactions_union(self, model, expr):
        scores = scorer_for(
            model, expr, select_subsystems=["Shunt"], select_reactions=["R1"]
        ).optimize_reactions()
        assert set(scores.index) == {"R1", "R3"}

    def test_selection_does_not_change_scores(self, model, expr):
        full = scorer_for(model, expr).optimize_reactions()
        part = scorer_for(model, expr, select_reactions=["R3"]).optimize_reactions()
        assert part.loc["R3", "c1"] == pytest.approx(full.loc["R3", "c1"])

    def test_unknown_names_warn_and_empty_selection_raises(self, model, expr):
        with pytest.warns(UserWarning, match="Subsystems not in the model"):
            with pytest.raises(ValueError, match="match no reaction"):
                scorer_for(model, expr, select_subsystems=["TCA"]).optimize_reactions()
