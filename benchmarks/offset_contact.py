"""Fixed, offset synthetic contact faces with pencil-and-paper force and heat."""
import json
if __package__:
    from .nonmatching import contact
else:
    from nonmatching import contact


def offset():
    case = contact(1, 2)
    structure = case["structure"]
    for point in structure["nodes_m"][8:]:
        point[1] += .004
    structure["fixed"] = list(range(3*len(structure["nodes_m"])))
    case["patches"][0]["overlap_m2"] = .006*.01
    case["thermal"]["fixed_K"] = {
        str(i): 320 if i < 8 else 290 for i in range(len(structure["nodes_m"]))}
    return case


if __name__ == "__main__":
    print(json.dumps(offset()))
