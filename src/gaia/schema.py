"""Leitura do arquivo config/fields.yaml."""
from dataclasses import dataclass, field
from pathlib import Path

import yaml


@dataclass(frozen=True)
class Field:
    name: str
    kind: str                      # enum | year | country | coord | ontology
    values: tuple = ()
    min: float = None
    max: float = None
    ontology: str = None

    @property
    def target_col(self) -> str:
        """Coluna onde o resultado final fica (ontologia gera uma coluna *_ID)."""
        return f"{self.name}_ID" if self.kind == "ontology" else self.name


@dataclass
class Schema:
    id_column: str
    fields: list = field(default_factory=list)

    def get(self, name: str) -> Field:
        for f in self.fields:
            if f.name == name:
                return f
        raise KeyError(name)

    def names(self) -> list:
        return [f.name for f in self.fields]

    def ontology_fields(self) -> list:
        return [f for f in self.fields if f.kind == "ontology"]

    def plain_fields(self) -> list:
        return [f for f in self.fields if f.kind != "ontology"]


def load_schema(path="config/fields.yaml") -> Schema:
    cfg = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    fields = []
    for name, spec in cfg["fields"].items():
        fields.append(Field(
            name=name, kind=spec["kind"], values=tuple(spec.get("values", [])),
            min=spec.get("min"), max=spec.get("max"), ontology=spec.get("ontology"),
        ))
    return Schema(id_column=cfg["id_column"], fields=fields)
