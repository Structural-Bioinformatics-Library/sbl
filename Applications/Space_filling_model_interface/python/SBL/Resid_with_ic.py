import re
from dataclasses import dataclass


@dataclass(frozen=True, order=True)
class Resid_with_ic:
    resid: int
    ins_code: str = " "

    def __post_init__(self):
        object.__setattr__(self, "resid", int(self.resid))
        object.__setattr__(self, "ins_code", self._normalize_ins_code(self.ins_code))

    @staticmethod
    def _normalize_ins_code(ins_code):
        if ins_code is None or ins_code == "":
            return " "
        if isinstance(ins_code, int):
            return chr(ins_code)
        return str(ins_code)

    @classmethod
    def coerce(cls, value):
        if isinstance(value, cls):
            return value
        if len(value) == 3:
            return cls(value[1], value[2])
        return cls(value[0], value[1])

    @classmethod
    def parse(cls, value):
        match = re.match(r"^(-?\d+)(.*)$", value)
        if not match:
            raise ValueError("Cannot parse residue id with insertion code: %s" % value)
        return cls(int(match.group(1)), match.group(2) or " ")

    def as_biopython_id(self):
        return (" ", self.resid, self.ins_code)

    def __iter__(self):
        yield self.resid
        yield self.ins_code

    def __getitem__(self, index):
        return (self.resid, self.ins_code)[index]

    def __str__(self):
        if self.ins_code == " ":
            return str(self.resid)
        return "%s%s" % (self.resid, self.ins_code)

    __repr__ = __str__
