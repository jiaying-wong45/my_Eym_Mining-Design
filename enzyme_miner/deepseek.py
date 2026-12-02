"""DeepSeek Flash client for a short explanation of completed runs."""

import json
import os
from urllib.error import HTTPError
from urllib.request import HTTPRedirectHandler, ProxyHandler, Request, build_opener

from .sources import ROOT, https_proxy


MODEL = "deepseek-flash"
ENDPOINT = "https://api.deepseek.com/chat/completions"
KEY_FILE = ROOT / "data" / "deepseek.local.json"


class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


class DeepSeekError(RuntimeError):
    pass


def api_key():
    key = os.getenv("DEEPSEEK_API_KEY")
    if key is None and KEY_FILE.is_file():
        try:
            key = json.loads(KEY_FILE.read_text(encoding="utf-8"))["api_key"]
        except (OSError, ValueError, KeyError, TypeError):
            raise DeepSeekError("invalid_local_config") from None
    if key is None:
        return None
    if not isinstance(key, str):
        raise DeepSeekError("invalid_local_config")
    key = key.strip()
    if key and (not key.isascii() or not key.isprintable() or " " in key):
        raise DeepSeekError("invalid_local_config")
    return key or None


def complete(key, messages, *, max_tokens):
    request = Request(
        ENDPOINT,
        data=json.dumps({"model": MODEL, "messages": messages, "max_tokens": max_tokens,
                         "thinking": {"type": "disabled"}}).encode("utf-8"),
        headers={"Content-Type": "application/json", "Authorization": f"Bearer {key}"},
        method="POST",
    )
    proxy = https_proxy()
    opener = build_opener(ProxyHandler({"https": proxy} if proxy else {}), NoRedirect())
    try:
        with opener.open(request, timeout=15) as response:
            body = json.loads(response.read(65536))
        message = body["choices"][0]["message"]["content"]
    except HTTPError as error:
        raise DeepSeekError(f"http_{error.code}") from None
    except OSError:
        raise DeepSeekError("connection_error") from None
    except (KeyError, IndexError, TypeError, ValueError):
        raise DeepSeekError("invalid_response") from None
    if not isinstance(message, str) or not message.strip():
        raise DeepSeekError("empty_response")
    return message.strip(), body.get("model", MODEL)


def summarize(result):
    """Send summary counts only. The response never enters ranking or model input."""
    try:
        if not (key := api_key()):
            return None
        facts = {
            "steps": [
                {"candidate_count": len(step["candidates"]),
                 "evidence_counts": {grade: step["evidence_counts"].get(grade, 0) for grade in "ABC"},
                 "available_prediction_count": len((step.get("performance_prediction") or {}).get("models", ())),
                 "missing_prediction_count": len((step.get("performance_prediction") or {}).get("missing_models", ()))}
                for step in result["steps"]
            ],
            "ranked_combinations": result["combination_ranking"]["count"],
        }
        prompt = (
            "用中文写两到三句结果摘要。仅复述输入中的统计事实，证据等级按 A/B/C 原样保留。"
            "预测覆盖数不能作为真实实验活性的证据。使用纯文本，避免链接、额外推断和操作建议。"
        )
        content, response_model = complete(key, [{"role": "system", "content": prompt},
                                                  {"role": "user", "content": json.dumps(facts)}], max_tokens=210)
        return {"status": "ok", "model": MODEL, "response_model": response_model, "summary": content}
    except DeepSeekError as error:
        return {"status": "unavailable", "model": MODEL, "reason": str(error)}


def main():
    try:
        key = api_key()
        if not key:
            raise DeepSeekError("missing_api_key")
        _, response_model = complete(key, [{"role": "user", "content": "Reply with OK."}], max_tokens=8)
    except DeepSeekError as error:
        raise SystemExit(f"DeepSeek {MODEL}: {error}") from None
    print(f"DeepSeek {MODEL}: ok ({response_model})")


if __name__ == "__main__":
    main()
