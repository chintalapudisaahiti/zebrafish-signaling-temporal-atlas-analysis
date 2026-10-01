"""
Stage 2 filter engine (no LLM):
  1) Expanded gold lexicons (stage2_filter_resources.json)
  2) Lemmatization (spaCy if available, else simple suffix strip)
  3) Embedding semantic similarity to seed sentences (sentence-transformers)

Pass rule: Intervention AND Readout (after basic validity checks).
Relational and zebrafish are annotation flags only.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any, Iterable

SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_RESOURCES = SCRIPT_DIR / "stage2_filter_resources.json"

# Fallback lexicons if JSON missing
_FALLBACK_INTERVENTION = (
    "inhibit", "inhibitor", "activate", "activation", "overexpress", "knockdown",
    "knock-out", "knockout", "ko ", "crisper", "crispr", "mutant", "mutation",
    "ligand", "siRNA", "shRNA", "pharmacologic", "pharmacological",
)
_FALLBACK_READOUT = (
    "phosphorylat", "phosphorylation", "kinase activity", "co-ip", "coimmunoprecipitat",
    "complex", "recruitment", "expression", "activation of", "pY", "phosphotyrosine",
)
_FALLBACK_RELATIONAL = (
    "downstream", "dependent", "requires", "require", "mediates", "mediated",
    "epistasis", "upstream", "regulates", "regulation of", "targets", "signaling to",
)
_FALLBACK_REJECT = (
    "kinome", "gene list", "heat map", "heatmap", "expression atlas",
    "co-mentioned", "coexpression survey",
)
_FALLBACK_ZF = ("zebrafish", "danio rerio", "danio", "d. rerio")


def contains_any(text: str, terms: Iterable[str]) -> bool:
    t = text.lower()
    return any(term.lower() in t for term in terms)


def simple_lemmatize_token(tok: str) -> str:
    t = tok.lower()
    if len(t) <= 3:
        return t
    for suf in (
        "ations", "ation", "itions", "ition", "ments", "ment",
        "nesses", "ness", "ings", "ing", "ied", "ies", "ily",
        "ally", "edly", "ers", "er", "ors", "or", "eds", "ed", "ly", "es", "s",
    ):
        if t.endswith(suf) and len(t) - len(suf) >= 3:
            return t[: -len(suf)]
    return t


class Stage2FilterEngine:
    def __init__(
        self,
        *,
        use_lemmatization: bool = True,
        use_embeddings: bool = True,
        embedding_threshold: float | None = None,
        resources_path: Path | None = None,
    ) -> None:
        self.resources_path = resources_path or DEFAULT_RESOURCES
        self.resources = self._load_resources()
        self.intervention_terms = tuple(self.resources.get("intervention_terms") or _FALLBACK_INTERVENTION)
        self.readout_terms = tuple(self.resources.get("readout_terms") or _FALLBACK_READOUT)
        self.relational_terms = tuple(self.resources.get("relational_terms") or _FALLBACK_RELATIONAL)
        self.reject_markers = tuple(self.resources.get("reject_markers") or _FALLBACK_REJECT)
        self.zebrafish_terms = tuple(self.resources.get("zebrafish_terms") or _FALLBACK_ZF)

        emb_cfg = self.resources.get("embedding") or {}
        self.embedding_threshold = (
            float(embedding_threshold)
            if embedding_threshold is not None
            else float(emb_cfg.get("default_threshold", 0.42))
        )
        self.embedding_model_name = str(
            emb_cfg.get("model_name") or "sentence-transformers/all-MiniLM-L6-v2"
        )

        self.nlp = None
        self.use_lemmatization = use_lemmatization
        self.lemma_backend = "none"
        if use_lemmatization:
            self.nlp, self.lemma_backend = self._init_lemmatizer()

        self.embedder = None
        self.seed_embeddings: dict[str, Any] = {}
        self._np = None
        self.use_embeddings = False
        self.embedding_backend = "disabled"
        if use_embeddings:
            ok, backend = self._init_embeddings()
            self.use_embeddings = ok
            self.embedding_backend = backend

    def _load_resources(self) -> dict:
        if self.resources_path.is_file():
            try:
                return json.loads(self.resources_path.read_text(encoding="utf-8"))
            except Exception as exc:
                print(f"  [WARN] Could not load {self.resources_path.name}: {exc}")
        return {}

    def _init_lemmatizer(self) -> tuple[Any, str]:
        try:
            import spacy  # type: ignore
        except ImportError:
            print("  Stage 2 lemmatization: spaCy not installed; using simple suffix strip.")
            return None, "simple_suffix"
        for model_name in ("en_core_web_sm", "en_core_web_md", "en_core_web_lg"):
            try:
                nlp = spacy.load(model_name, disable=["parser", "ner"])
                print(f"  Stage 2 lemmatization: spaCy ({model_name})")
                return nlp, f"spacy:{model_name}"
            except Exception:
                continue
        print(
            "  Stage 2 lemmatization: spaCy installed but no model found; "
            "run `python -m spacy download en_core_web_sm`. Using simple suffix strip."
        )
        return None, "simple_suffix"

    def _init_embeddings(self) -> tuple[bool, str]:
        try:
            from sentence_transformers import SentenceTransformer  # type: ignore
            import numpy as np  # type: ignore
        except ImportError:
            print(
                "  Stage 2 embeddings: sentence-transformers not installed; "
                "lexicon+lemma only. pip install sentence-transformers"
            )
            return False, "unavailable"

        try:
            print(f"  Stage 2 embeddings: loading {self.embedding_model_name} ...")
            model = SentenceTransformer(self.embedding_model_name)
            self.embedder = model
            self._np = np
            for cls_name, key in (
                ("intervention", "intervention_seed_sentences"),
                ("readout", "readout_seed_sentences"),
                ("relational", "relational_seed_sentences"),
            ):
                seeds = list(self.resources.get(key) or [])
                if not seeds:
                    continue
                emb = model.encode(seeds, normalize_embeddings=True, show_progress_bar=False)
                self.seed_embeddings[cls_name] = np.asarray(emb, dtype=float)
            print(f"  Stage 2 embeddings: ready (threshold={self.embedding_threshold:.2f})")
            return True, self.embedding_model_name
        except Exception as exc:
            print(f"  [WARN] Stage 2 embeddings disabled: {exc}")
            self.embedder = None
            self.seed_embeddings = {}
            return False, f"failed:{exc}"

    def normalize_for_lexicon(self, text: str) -> str:
        if not text:
            return ""
        if self.nlp is not None:
            doc = self.nlp(text)
            return " ".join(tok.lemma_.lower() for tok in doc if not tok.is_space)
        tokens = re.findall(r"[A-Za-z0-9][A-Za-z0-9\-/]*", text.lower())
        return " ".join(simple_lemmatize_token(t) for t in tokens)

    def _lexicon_hit(self, normalized_text: str, raw_text: str, terms: tuple[str, ...]) -> bool:
        return contains_any(raw_text, terms) or contains_any(normalized_text, terms)

    def _split_sentences(self, text: str) -> list[str]:
        parts = re.split(r"(?<=[.!?])\s+|\n+", text.strip())
        out = [p.strip() for p in parts if len(p.strip()) >= 20]
        if not out and text.strip():
            out = [text.strip()[:1000]]
        return out[:12]

    def _embedding_max_sim(self, text: str, class_name: str) -> float:
        if not self.use_embeddings or self.embedder is None or self._np is None:
            return 0.0
        seeds = self.seed_embeddings.get(class_name)
        if seeds is None or len(seeds) == 0:
            return 0.0
        sents = self._split_sentences(text)
        if not sents:
            return 0.0
        sent_emb = self.embedder.encode(sents, normalize_embeddings=True, show_progress_bar=False)
        sent_emb = self._np.asarray(sent_emb, dtype=float)
        sims = sent_emb @ seeds.T
        return float(sims.max()) if sims.size else 0.0

    @staticmethod
    def _via(lex: bool, emb: bool) -> str:
        if lex and emb:
            return "lexicon+embedding"
        if lex:
            return "lexicon"
        if emb:
            return "embedding"
        return "none"

    def language_flags(self, text: str) -> dict:
        norm = self.normalize_for_lexicon(text) if self.use_lemmatization else text.lower()

        lex_int = self._lexicon_hit(norm, text, self.intervention_terms)
        lex_read = self._lexicon_hit(norm, text, self.readout_terms)
        lex_rel = self._lexicon_hit(norm, text, self.relational_terms)
        mentions_zf = contains_any(text, self.zebrafish_terms)

        emb_int_sim = self._embedding_max_sim(text, "intervention") if self.use_embeddings else 0.0
        emb_read_sim = self._embedding_max_sim(text, "readout") if self.use_embeddings else 0.0
        emb_rel_sim = self._embedding_max_sim(text, "relational") if self.use_embeddings else 0.0

        emb_int = emb_int_sim >= self.embedding_threshold
        emb_read = emb_read_sim >= self.embedding_threshold
        emb_rel = emb_rel_sim >= self.embedding_threshold

        return {
            "has_intervention": bool(lex_int or emb_int),
            "has_readout": bool(lex_read or emb_read),
            "has_relational": bool(lex_rel or emb_rel),
            "mentions_zebrafish": bool(mentions_zf),
            "intervention_via": self._via(lex_int, emb_int),
            "readout_via": self._via(lex_read, emb_read),
            "relational_via": self._via(lex_rel, emb_rel),
            "intervention_embedding_sim": round(emb_int_sim, 4),
            "readout_embedding_sim": round(emb_read_sim, 4),
            "relational_embedding_sim": round(emb_rel_sim, 4),
            "lemma_backend": self.lemma_backend,
            "embedding_backend": self.embedding_backend,
            "embedding_threshold": self.embedding_threshold,
        }

    def filter_candidate(self, cand: dict, rtk_syms: list[str], nrtk_syms: list[str]) -> dict:
        title = cand.get("title") or ""
        abstract = cand.get("abstract") or ""
        text = f"{title} {abstract}".strip()
        low = text.lower()
        pubtypes = [str(p).lower() for p in (cand.get("pubtypes") or [])]

        empty_flags = {
            "has_intervention": False,
            "has_readout": False,
            "has_relational": False,
            "mentions_zebrafish": False,
            "intervention_via": "none",
            "readout_via": "none",
            "relational_via": "none",
            "intervention_embedding_sim": 0.0,
            "readout_embedding_sim": 0.0,
            "relational_embedding_sim": 0.0,
            "lemma_backend": self.lemma_backend,
            "embedding_backend": self.embedding_backend,
            "embedding_threshold": self.embedding_threshold,
        }
        flags = self.language_flags(text) if text else empty_flags
        has_int = flags["has_intervention"]
        has_read = flags["has_readout"]

        def reject(reason: str) -> dict:
            return {"passed": False, "filter_reason": reason, **flags}

        if not text:
            return reject("empty_abstract_and_title")
        if "retraction" in " ".join(pubtypes) or "retracted" in low:
            return reject("retracted")

        has_r = any(s.lower() in low for s in rtk_syms if s)
        has_n = any(s.lower() in low for s in nrtk_syms if s)
        if not (has_r and has_n):
            return reject("missing_gene_cooccurrence_in_text")

        if contains_any(text, self.reject_markers) and not (has_int and has_read):
            return reject("kinome_or_list_without_intervention_and_readout")
        if "review" in pubtypes and not (has_int and has_read):
            return reject("review_without_intervention_and_readout")

        if not has_int and not has_read:
            return reject("missing_intervention_and_readout")
        if not has_int:
            return reject("missing_intervention")
        if not has_read:
            return reject("missing_readout")

        return {"passed": True, "filter_reason": "passed", **flags}
