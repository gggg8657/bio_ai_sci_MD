"""
provider.py
===========
LLM Provider abstraction layer.

Qwen3 8B 모델을 Ollama 또는 vLLM 백엔드로 호출하는 통합 인터페이스.
"none" 모드에서는 LLM을 호출하지 않고 None을 반환하여 기존 규칙 기반 로직이 동작한다.

Providers:
    - NoneProvider:   LLM 미사용 (규칙 기반 폴백)
    - OllamaProvider: Ollama REST API (http://localhost:11434)
    - VLLMProvider:   vLLM OpenAI-compatible API (http://localhost:8000)

Factory:
    create_provider(config) -> LLMProvider
"""

from __future__ import annotations

import json
import logging
import urllib.error
import urllib.request
from abc import ABC, abstractmethod
from typing import Any, Dict, List, Optional

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Default configuration
# ---------------------------------------------------------------------------

DEFAULT_MODEL = "qwen3:8b"
DEFAULT_OLLAMA_URL = "http://localhost:11434"
DEFAULT_VLLM_URL = "http://localhost:8000"
DEFAULT_TEMPERATURE = 0.3
DEFAULT_MAX_TOKENS = 4096
DEFAULT_TIMEOUT = 60  # seconds


# ---------------------------------------------------------------------------
# Abstract Base
# ---------------------------------------------------------------------------

class LLMProvider(ABC):
    """LLM 호출을 위한 추상 기본 클래스."""

    def __init__(self, model: str = DEFAULT_MODEL) -> None:
        self.model = model

    @abstractmethod
    def generate(
        self,
        prompt: str,
        *,
        system_prompt: Optional[str] = None,
        json_mode: bool = False,
        temperature: float = DEFAULT_TEMPERATURE,
        max_tokens: int = DEFAULT_MAX_TOKENS,
    ) -> Optional[str]:
        """프롬프트에 대한 LLM 응답을 생성한다.

        Args:
            prompt: 사용자 프롬프트 (메인 질문/지시)
            system_prompt: 시스템 프롬프트 (역할 설정)
            json_mode: True이면 JSON 형식 응답을 강제
            temperature: 생성 온도 (0.0~1.0)
            max_tokens: 최대 생성 토큰 수

        Returns:
            LLM 응답 문자열. NoneProvider는 None 반환.
        """
        ...

    def generate_json(
        self,
        prompt: str,
        *,
        system_prompt: Optional[str] = None,
        temperature: float = DEFAULT_TEMPERATURE,
        max_tokens: int = DEFAULT_MAX_TOKENS,
    ) -> Optional[Dict[str, Any]]:
        """JSON 모드로 생성하고 파싱된 dict를 반환한다.

        Returns:
            파싱된 JSON dict, 또는 파싱 실패 시 None.
        """
        raw = self.generate(
            prompt,
            system_prompt=system_prompt,
            json_mode=True,
            temperature=temperature,
            max_tokens=max_tokens,
        )
        if raw is None:
            return None
        try:
            return json.loads(raw)
        except json.JSONDecodeError:
            # JSON 블록 추출 시도 (```json ... ```)
            return _extract_json_block(raw)

    @property
    def provider_name(self) -> str:
        return self.__class__.__name__

    def __repr__(self) -> str:
        return f"{self.provider_name}(model={self.model!r})"


# ---------------------------------------------------------------------------
# NoneProvider (rule-based fallback)
# ---------------------------------------------------------------------------

class NoneProvider(LLMProvider):
    """LLM을 호출하지 않는 더미 프로바이더.

    기존 규칙 기반 에이전트 로직이 그대로 동작하도록 None을 반환한다.
    """

    def __init__(self) -> None:
        super().__init__(model="none")

    def generate(
        self,
        prompt: str,
        *,
        system_prompt: Optional[str] = None,
        json_mode: bool = False,
        temperature: float = DEFAULT_TEMPERATURE,
        max_tokens: int = DEFAULT_MAX_TOKENS,
    ) -> Optional[str]:
        return None


# ---------------------------------------------------------------------------
# OllamaProvider
# ---------------------------------------------------------------------------

class OllamaProvider(LLMProvider):
    """Ollama REST API를 통한 LLM 호출.

    Ollama는 로컬에서 Qwen3 8B를 실행한다.
    - 엔드포인트: POST /api/chat
    - JSON 모드: format="json" 파라미터로 네이티브 지원
    """

    def __init__(
        self,
        model: str = DEFAULT_MODEL,
        base_url: str = DEFAULT_OLLAMA_URL,
        timeout: int = DEFAULT_TIMEOUT,
    ) -> None:
        super().__init__(model=model)
        self.base_url = base_url.rstrip("/")
        self.timeout = timeout

    def generate(
        self,
        prompt: str,
        *,
        system_prompt: Optional[str] = None,
        json_mode: bool = False,
        temperature: float = DEFAULT_TEMPERATURE,
        max_tokens: int = DEFAULT_MAX_TOKENS,
    ) -> Optional[str]:
        messages: List[Dict[str, str]] = []
        if system_prompt:
            messages.append({"role": "system", "content": system_prompt})
        messages.append({"role": "user", "content": prompt})

        payload: Dict[str, Any] = {
            "model": self.model,
            "messages": messages,
            "stream": False,
            "options": {
                "temperature": temperature,
                "num_predict": max_tokens,
            },
        }
        if json_mode:
            payload["format"] = "json"

        url = f"{self.base_url}/api/chat"
        return self._post(url, payload)

    def _post(self, url: str, payload: Dict[str, Any]) -> Optional[str]:
        """HTTP POST 요청을 보내고 응답을 반환한다."""
        data = json.dumps(payload).encode("utf-8")
        req = urllib.request.Request(
            url,
            data=data,
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        try:
            with urllib.request.urlopen(req, timeout=self.timeout) as resp:
                body = json.loads(resp.read().decode("utf-8"))
                return body.get("message", {}).get("content", "")
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError) as e:
            logger.error("Ollama API error: %s", e)
            return None
        except Exception as e:
            logger.error("Ollama unexpected error: %s", e)
            return None


# ---------------------------------------------------------------------------
# VLLMProvider
# ---------------------------------------------------------------------------

class VLLMProvider(LLMProvider):
    """vLLM OpenAI-compatible API를 통한 LLM 호출.

    vLLM 서버는 OpenAI 호환 엔드포인트를 제공한다.
    - 엔드포인트: POST /v1/chat/completions
    - JSON 모드: response_format={"type": "json_object"}
    """

    def __init__(
        self,
        model: str = DEFAULT_MODEL,
        base_url: str = DEFAULT_VLLM_URL,
        api_key: Optional[str] = None,
        timeout: int = DEFAULT_TIMEOUT,
    ) -> None:
        super().__init__(model=model)
        self.base_url = base_url.rstrip("/")
        self.api_key = api_key or "EMPTY"  # vLLM default
        self.timeout = timeout

    def generate(
        self,
        prompt: str,
        *,
        system_prompt: Optional[str] = None,
        json_mode: bool = False,
        temperature: float = DEFAULT_TEMPERATURE,
        max_tokens: int = DEFAULT_MAX_TOKENS,
    ) -> Optional[str]:
        messages: List[Dict[str, str]] = []
        if system_prompt:
            messages.append({"role": "system", "content": system_prompt})
        messages.append({"role": "user", "content": prompt})

        payload: Dict[str, Any] = {
            "model": self.model,
            "messages": messages,
            "temperature": temperature,
            "max_tokens": max_tokens,
        }
        if json_mode:
            payload["response_format"] = {"type": "json_object"}

        url = f"{self.base_url}/v1/chat/completions"
        return self._post(url, payload)

    def _post(self, url: str, payload: Dict[str, Any]) -> Optional[str]:
        """HTTP POST 요청을 보내고 응답을 반환한다."""
        data = json.dumps(payload).encode("utf-8")
        headers = {
            "Content-Type": "application/json",
            "Authorization": f"Bearer {self.api_key}",
        }
        req = urllib.request.Request(url, data=data, headers=headers, method="POST")
        try:
            with urllib.request.urlopen(req, timeout=self.timeout) as resp:
                body = json.loads(resp.read().decode("utf-8"))
                choices = body.get("choices", [])
                if choices:
                    return choices[0].get("message", {}).get("content", "")
                return None
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError) as e:
            logger.error("vLLM API error: %s", e)
            return None
        except Exception as e:
            logger.error("vLLM unexpected error: %s", e)
            return None


# ---------------------------------------------------------------------------
# Factory
# ---------------------------------------------------------------------------

def create_provider(
    config: Optional[Dict[str, Any]] = None,
    model_override: Optional[str] = None,
) -> LLMProvider:
    """설정에서 적절한 LLM 프로바이더를 생성한다.

    Config structure (pipeline_config.yaml):
        llm:
          provider: "ollama" | "vllm" | "none"
          model: "qwen3:8b"
          base_url: "http://localhost:11434"
          api_key: null
          timeout: 60
          temperature: 0.3
          max_tokens: 4096

    Args:
        config: 파이프라인 설정 dict. None이면 NoneProvider 반환.
        model_override: 설정 파일의 모델명을 덮어쓸 모델명. None이면 config 값 사용.

    Returns:
        LLMProvider 인스턴스
    """
    if config is None:
        return NoneProvider()

    llm_cfg = config.get("llm", {})
    provider_type = llm_cfg.get("provider", "none").lower()
    model = model_override or llm_cfg.get("model", DEFAULT_MODEL)
    timeout = llm_cfg.get("timeout", DEFAULT_TIMEOUT)

    if provider_type == "ollama":
        base_url = llm_cfg.get("base_url", DEFAULT_OLLAMA_URL)
        logger.info("LLM Provider: Ollama (%s @ %s)", model, base_url)
        return OllamaProvider(model=model, base_url=base_url, timeout=timeout)

    if provider_type == "vllm":
        base_url = llm_cfg.get("base_url", DEFAULT_VLLM_URL)
        api_key = llm_cfg.get("api_key")
        logger.info("LLM Provider: vLLM (%s @ %s)", model, base_url)
        return VLLMProvider(
            model=model, base_url=base_url, api_key=api_key, timeout=timeout,
        )

    logger.info("LLM Provider: None (rule-based mode)")
    return NoneProvider()


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _extract_json_block(text: str) -> Optional[Dict[str, Any]]:
    """마크다운 코드 블록에서 JSON을 추출한다."""
    import re
    pattern = r"```(?:json)?\s*\n?(.*?)\n?\s*```"
    match = re.search(pattern, text, re.DOTALL)
    if match:
        try:
            return json.loads(match.group(1))
        except json.JSONDecodeError:
            pass
    # 중괄호로 시작/끝 추출 시도
    brace_start = text.find("{")
    brace_end = text.rfind("}")
    if brace_start != -1 and brace_end > brace_start:
        try:
            return json.loads(text[brace_start : brace_end + 1])
        except json.JSONDecodeError:
            pass
    return None
