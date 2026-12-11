"""Local ASGI service for the enzyme mining workflow."""

from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, ValidationError
from starlette.applications import Starlette
from starlette.concurrency import run_in_threadpool
from starlette.requests import Request
from starlette.responses import JSONResponse
from starlette.routing import Route

from .agent import ReactionChoicesRequired, execute
from .mining_ranking import DEFAULT_R7_RERANKER
from .reactions import ReactionDetailsRequired, ReactionNotFound
from .sources import CASES, QUERY_ONLY


class ResearchRequest(BaseModel):
    model_config = ConfigDict(extra="forbid")

    request: str | None = Field(default=None, min_length=1, max_length=1000)
    substrates: list[str] | None = Field(default=None, min_length=1, max_length=20)
    products: list[str] | None = Field(default=None, min_length=1, max_length=20)
    workflow: Literal["auto", "multichannel", "analysis"] = "auto"
    r7_reranker: Literal["r7", "sequence_weighted", "mmseqs2", "ezhit", "adaptive", "adaptive_prefix",
                          "adaptive_shortlist"] = DEFAULT_R7_RERANKER
    limit: int | None = Field(default=None, ge=1, le=30)
    similarity: float = Field(default=0.95, ge=0.8, le=1.0)
    species: str = Field(default="", max_length=140)
    seed_examples: str = Field(default="", max_length=6500)
    weights: dict[str, float] | None = None
    sync: bool = False
    protein_lookup_online: bool = True
    exploratory_models: bool | None = None
    confirmed_rhea: int | None = Field(default=None, ge=1)
    reaction_choices: dict[str, int] | None = None
    reaction_structure: str | None = Field(default=None, min_length=1, max_length=12000)
    allow_partial_structure: bool = False

    def reaction_input(self):
        if self.request is not None and self.substrates is None and self.products is None:
            return self.request
        if self.request is None and self.substrates and self.products:
            if not all(term.strip() for term in (*self.substrates, *self.products)):
                raise ValueError("底物或产物名称不能为空。")
            return " + ".join(self.substrates) + " -> " + " + ".join(self.products)
        raise ValueError("请填写反应名称或反应式，或同时提供底物和产物。")


async def catalog(_request):
    return JSONResponse({
        "status": "ok",
        "cases": [{"id": key, "title": case["title"], "input": case["target"]} for key, case in CASES.items()],
    })


async def research(http: Request):
    try:
        body = await http.body()
        if len(body) > 24576:
            return JSONResponse({"error": "请求体超出大小上限。"}, status_code=413)
        query = ResearchRequest.model_validate_json(body)
        result = await run_in_threadpool(
            execute, query.reaction_input(), query.limit, query.similarity, query.species, query.weights,
            sync=False, seed_examples=query.seed_examples, exploratory_models=query.exploratory_models,
            sync_literature=QUERY_ONLY, workflow=query.workflow, reaction_lookup_online=True, candidate_lookup_online=True,
            r7_reranker=query.r7_reranker if "r7_reranker" in query.model_fields_set else None,
            require_reaction_choices=True, confirmed_rhea=query.confirmed_rhea, reaction_choices=query.reaction_choices,
            reaction_structure=query.reaction_structure, allow_partial_structure=query.allow_partial_structure,
            protein_lookup_online=query.protein_lookup_online,
        )
    except ReactionChoicesRequired as error:
        return JSONResponse({"status": "reaction_confirmation_required", "error": str(error), "steps": error.steps},
                            status_code=409)
    except ReactionDetailsRequired as error:
        status_code = 422 if all(step.get("has_reaction_identifier_or_equation") is False for step in error.steps) else 409
        return JSONResponse({"status": "reaction_details_required", "error": str(error), "steps": error.steps},
                            status_code=status_code)
    except ReactionNotFound as error:
        return JSONResponse({"status": "reaction_unresolved", "error": str(error)}, status_code=422)
    except (ValidationError, ValueError) as error:
        return JSONResponse({"error": str(error)}, status_code=422)
    except OSError as error:
        return JSONResponse({"error": str(error)}, status_code=503)
    return JSONResponse(result)


app = Starlette(routes=[
    Route("/health", catalog),
    Route("/research", research, methods=["POST"]),
])
