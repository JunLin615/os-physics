"""Finite-volume coolant stations cut by an embedded jacket shell."""
import numpy as np


def allocate(solids, report, groups, cooling, network):
    capacities = list(network["capacity_J_K"])
    cv = cooling["heat_capacity_J_m3K"]
    paths = {node:(k,j) for k,b in enumerate(cooling["branches"])
             for j,node in enumerate(b["nodes"])}
    owners,stations = {},{}
    if not isinstance(groups,dict) or not groups or set(groups)-report.keys():
        raise ValueError("map a closed shell body to liquid segments")
    if len(capacities)!=len(network["initial_K"]) or not 0<cv<np.inf:
        raise ValueError("give one capacity entry per node and positive liquid heat capacity")
    for name,segments in groups.items():
        body = solids[name]
        audit = report[name]
        eps = audit["zero_fraction_threshold"]
        fractions = 1-np.asarray(audit["solid_fraction"])
        volume = fractions*audit["full_cell_m3"]
        cells = set(np.flatnonzero(fractions>eps).tolist())
        if not cells:
            raise ValueError("no resolved shell volume")
        graph = {i:set() for i in cells}
        for i,j,f in zip(body.i,body.j,body.fraction):
            if i in cells and j in cells and 1-f>eps:
                graph[i].add(int(j))
                graph[j].add(int(i))
        owner = owners[name] = {}
        rows = []
        for segment in segments:
            if set(segment)!={"node","cells"} or not segment["cells"]:
                raise ValueError("give nonempty shell cells and a local fluid node")
            node = segment["node"]
            if (type(node) is not int or node not in paths or not 0<=node<len(capacities)
                    or capacities[node] is not None):
                raise ValueError("give a distinct branch node with null capacity for each segment")
            ids = segment["cells"]
            for i in ids:
                if type(i) is not int or i not in cells or i in owner:
                    raise ValueError("give distinct resolved liquid cells")
                owner[i] = node
            pending = [ids[0]]
            left = set(ids)
            while pending:
                i = pending.pop()
                if i in left:
                    left.remove(i)
                    pending.extend(graph[i] & left)
            if left:
                raise ValueError("disconnected shell segment, check grid or station assignment")
            v = float(volume[ids].sum())
            capacities[node] = cv*v
            k,j = paths[node]
            stations[node] = dict(node=node,cells=list(ids),branch=k,position=j,
                                  volume_m3=v,capacity_J_K=cv*v,wall_m2=0.)
            rows.append(stations[node])
        if cells!=set(owner):
            raise ValueError("assign every resolved liquid cell to a segment")
        interfaces = {tuple(sorted((owner[i],owner[j]))) for i in cells for j in graph[i]}
        for branch in cooling["branches"]:
            for i,j in zip(branch["nodes"],branch["nodes"][1:]):
                if i in owner.values() and j in owner.values() and tuple(sorted((i,j))) not in interfaces:
                    raise ValueError("consecutive shell stations require a shared liquid opening")
        audit.update(segments=rows,unassigned_m3=audit["removed_m3"]-sum(s["volume_m3"] for s in rows))
    return owners,stations,capacities


def balances(flow, stations, offset, old, heat, dt, patches):
    """Read actual upstream temperatures after reversal, including junction mixing."""
    rows = []
    wall = dict.fromkeys(stations,0.)
    for patch,power in zip(patches,heat["patch_W"]):
        node = patch[3]-offset
        if node in wall and patch[6] is None:
            wall[node] += power*dt
    for stream in flow["streams"]:
        upstream = stream["inlet_K"]
        for i in stream["nodes"]:
            t = heat["temperature_K"][i]
            node = i-offset
            if node in stations:
                station = stations[node]
                q = flow["network"]["flow_m3_s"][station["branch"]][0]
                advected = dt*stream["capacity_rate_W_K"]*(upstream-t)
                stored = station["capacity_J_K"]*(t-old[i])
                rows.append(dict(node=node,flow_m3_s=q,throughput_m3=dt*abs(q),
                                 inlet_K=upstream,temperature_K=t,advected_J=advected,
                                 wall_J=wall[node],stored_J=stored,
                                 other_net_J=stored-wall[node]-advected))
            upstream = t
    flow["shell_segments"] = rows
