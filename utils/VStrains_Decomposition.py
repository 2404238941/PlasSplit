from utils.VStrains_Utilities import *
from utils.VStrains_IO import store_reinit_graph
import matplotlib.pyplot as plt
import numpy


def link_split(
    sec_comb: list,
    kept_link: dict,
    in_usage: dict,
    in_capacity: dict,
    out_usage: dict,
    out_capacity: dict,
    logger,
):
    """update split plan using paired end & single end information"""
    logger.debug("attempt to split via paired end information")
    sorted_sec_comb = sorted(sec_comb, key=lambda x: x[2], reverse=True)
    for uid, wid, pe in sorted_sec_comb:
        if pe <= 0:
            break
        logger.debug("-----SEC LINK {0} -> {1} PE: {2}".format(uid, wid, pe))
        logger.debug("Capacity: {0} -> {1}".format(in_capacity[uid], out_capacity[wid]))
        logger.debug("- distinct compatiable case, added")
        in_usage[uid] += 1
        out_usage[wid] += 1
        kept_link[(uid, wid)] = ((in_capacity[uid] + out_capacity[wid]) / 2, pe)
    return


def cov_split(
    us: list,
    ws: list,
    kept_link: dict,
    in_usage: dict,
    in_capacity: dict,
    out_usage: dict,
    out_capacity: dict,
    logger,
):
    """update split plan using coverage information"""
    logger.info("attempt to split via coverage information")
    logger.debug(
        "align paired end/single end information first (if any) to isolated nodes"
    )

    logger.debug("obtain best match via coverage similarity")

    #modified ： balance split 之前仅考虑contig path,视为确定路径，这里仅考虑未使用过的入点和出点来进行双射
    # 若入点和出点有交集A,则一定会建立A->A的映射，不利于分割
    unused_in_capacity = {}
    unused_out_capacity = {}
    for uid in us:
        if in_usage[uid]==0:
            unused_in_capacity[uid] = in_capacity[uid]
    for wid in ws:
        if out_usage[wid]==0:
            unused_out_capacity[wid] = out_capacity[wid]
    unused_in = list(unused_in_capacity.keys())
    unused_out = list(unused_out_capacity.keys())
    logger.info(f"unused_in:{unused_in}")
    logger.info(f"unused_out:{unused_out}")
    
    if len(unused_in)==0 or len(unused_out)==0:
        logger.info("可能一条边有多个support contig 支持,跳过")
        return 
    for uid in unused_in:
        if in_usage[uid] > 0:
            continue
        opt_ws = sorted(unused_out, key=lambda wwid: abs(unused_in_capacity[uid] - unused_out_capacity[wwid]))
        wid = opt_ws[0]
        opt_us = sorted(unused_in, key=lambda uuid: abs(unused_in_capacity[uuid] - unused_out_capacity[wid]))
        if opt_us[0] == uid and out_usage[wid] == 0 and (uid, wid) not in kept_link:
            delta = 1.2 * abs(in_capacity[uid] - out_capacity[wid])
            logger.info(
                "Found coverage best match: {0} -> {1} with cov: {2}, {3}, checking delta bound: {4}".format(
                    uid, wid, in_capacity[uid], out_capacity[wid], delta
                )
            )

            # 如果一个入点和多个出点的差值接近不能直接建立映射
            if (
                #modified 防止ops_us[1]越界
                (len(opt_us)>1 and abs(unused_in_capacity[opt_us[1]] - unused_out_capacity[wid]) <= delta)
                or(len(opt_ws)>1 and abs(unused_in_capacity[uid] - unused_out_capacity[opt_ws[1]]) <= delta)
            ):
                logger.info("ambiguous matching, skip")
            else:
                logger.info("added")
                in_usage[uid] += 1
                out_usage[wid] += 1
                kept_link[(uid, wid)] = (
                    (in_capacity[uid] + out_capacity[wid]) / 2
                )
                

    # for uid in us:
    #     if in_usage[uid] > 0:
    #         continue
    #     opt_ws = sorted(ws, key=lambda wwid: abs(in_capacity[uid] - out_capacity[wwid]))
    #     wid = opt_ws[0]
    #     opt_us = sorted(us, key=lambda uuid: abs(in_capacity[uuid] - out_capacity[wid]))
    #     if opt_us[0] == uid and out_usage[wid] == 0 and (uid, wid) not in kept_link:
    #         delta = 2 * abs(in_capacity[uid] - out_capacity[wid])
    #         logger.debug(
    #             "Found coverage best match: {0} -> {1} with cov: {2}, {3}, checking delta bound: {4}".format(
    #                 uid, wid, in_capacity[uid], out_capacity[wid], delta
    #             )
    #         )
    #         if (
    #             abs(in_capacity[opt_us[1]] - out_capacity[wid]) <= delta
    #             or abs(in_capacity[uid] - out_capacity[opt_ws[1]]) <= delta
    #         ):
    #             logger.debug("ambiguous matching, skip")
    #         else:
    #             logger.debug("added")
    #             in_usage[uid] += 1
    #             out_usage[wid] += 1
    #             kept_link[(uid, wid)] = (
    #                 (in_capacity[uid] + out_capacity[wid]) / 2
    #             )
    return


def balance_split(
    graph: Graph,
    simp_node_dict: dict,
    simp_edge_dict: dict,
    contig_dict: dict,
    logger: Logger,
    ref_file: str,
    temp_dir: str,
    count_id: int,
    threshold,
    use_cov:bool,
    has_split_via_cov:bool,
):
    if use_cov:
        logger.info(
            "balance split using contigs&coverage information.."
        )
    else:
         logger.info(
            "balance split using contig information.."
        )

    # detect all non-trivial branches right now
    non_trivial_branches = get_non_trivial_branches(graph, simp_node_dict)
    split_branches = []
    node_to_contig_dict, _ = contig_map_node(contig_dict)
    for no, node in non_trivial_branches.items():
        us = [
            graph.vp.id[e.source()]
            for e in node.in_edges()
            if graph.ep.color[e] == "black"
        ]
        ws = [
            graph.vp.id[e.target()]
            for e in node.out_edges()
            if graph.ep.color[e] == "black"
        ]
        logger.info("---------------------------------------------")
        logger.info(
            "current non trivial branch: {0}, in-degree: {1}, out-degree: {2}".format(
                no, len(us), len(ws)
            ))
        logger.info(f"in_node:{us}, out_node:{ws}")
        

        # authenticate if split-able
        if not is_non_trivial(graph, node):
            logger.info(
                "current non-trivial branch: {0} is not non-trivial, potential bug".format(
                    no
                )
            )
            continue
        
        if len(us) != len(ws):
            logger.info("Not N-N split, skip")
            continue

        # add contig supports
        # support_contigs为包含当前节点的contig
        support_contigs = node_to_contig_dict.get(no, [])
        con_info = {}
        for cno in support_contigs:
            [contig, clen, ccov] = contig_dict[cno]
            #modified： 由于取消了contig_path中的去重操作，这里一个path可能有多个support contig，这里需要遍历
            locs = [loc for loc, node in enumerate(contig) if node == no]
            #获得no在这个subpath中的位置
            for loc in locs:
                if loc > 0 and loc < len(contig) - 1:
                    con_info[(contig[loc - 1], contig[loc + 1])] = con_info.get(
                        (contig[loc - 1], contig[loc + 1]), []
                    )
                    #记录包含当前节点的边，并将其对应到具体的support contig
                    con_info[(contig[loc - 1], contig[loc + 1])].append((cno, clen, ccov))
                print_contig(
                    cno,
                    clen,
                    round(ccov, 2),
                    contig[max(loc - 1, 0) : loc + 2],
                    logger,
                    "support contig",
                )
                logger.info(f"full path : {contig}")

        kept_link = {}
        contig_support_link = {}
        # sec_comb = []
        # init node usage for current branch
        #记录当前节点两侧的节点以及边的cov
        in_usage = dict.fromkeys(us, 0)
        in_capacity = {}
        for uid in us:
            in_capacity[uid] = graph.ep.flow[simp_edge_dict[(uid, no)]]

        out_usage = dict.fromkeys(ws, 0)
        out_capacity = {}
        for wid in ws:
            out_capacity[wid] = graph.ep.flow[simp_edge_dict[(no, wid)]]


        # align contig link first, and update status
        logger.info("align contig link first")

        #contig path info split
        for uid in us:
            for wid in ws:
                logger.debug("---------------------")
                u = simp_node_dict[uid]
                w = simp_node_dict[wid]              
                accept = False

                #如果有contig path info 支持,选择这条边
                if (uid, wid) in con_info:
                    logger.info(
                        "current link supported by contig: {0}, added".format(
                            con_info[(uid, wid)]
                        )
                    )
                    accept = True
                #modified
                #这个条件会导致折叠的小环被直接剥离
                #如1 0 11 0 2 , 0的入边有1和11， 出边有2和11,如果遍历到了uid==wid==11，则它会被直接剥离
                # #当前节点的入点和出点相同，为self-loop，选择这条边
                # if uid == wid:
                #     logger.info(
                #         "current link is a self link: {0}, potential cyclic strain, added".format(
                #             uid
                #         )
                #     )
                #     accept = True

                if accept:
                    #记录选中的边，它们capcity为这两条边（u->cur, cur->w）的flow的均值
                    logger.info(f"({uid}, {wid} kept link accepted)")
                    in_usage[uid] += 1
                    out_usage[wid] += 1
                    kept_link[(uid, wid)] = (
                        (in_capacity[uid] + out_capacity[wid]) / 2
                    )
                    contig_support_link[(uid, wid)] = kept_link[(uid, wid)]
                # else:
                    # logger.info("current link is secondary choice, process later")
                    # sec_comb.append((uid, wid))

        # link split and cov split
        # secondary split, via link first, then coverage

        if use_cov :
            cov_split(
                us,
                ws,
                kept_link,
                in_usage,
                in_capacity,
                out_usage,
                out_capacity,
                logger,
            )
        
        if not (
            all([u == 1 for u in in_usage.values()])
            and all([v == 1 for v in out_usage.values()])
        ):
        # #modified 
        # #入边和出边的交集可以允许大于一，如1 0 11 0 2 其中0的度就大于1
        # if not (
        #     (all([u == 1 for u in in_usage.values()])
        #     and all([v == 1 for v in out_usage.values()]))
        #     or
        #     (all(in_usage[k] == 2 and out_usage[k]==2 for k in common_key)
        #     and all(in_usage[u] == 1 for u in set(in_usage.keys())-common_key)
        #     and all(out_usage[v] == 1 for v in set(out_usage.keys())-common_key)
        #     )
        # ):
            logger.info(f"in_usage = {in_usage}")
            logger.info(f"out_usage = {out_usage}")
            logger.info("->Not satisfy N-N split, skip: {0}".format(kept_link))
            continue
            
        threshold_type = 1

        if threshold_type == 1: 
            #modified1: 仅计算cov支持的worst_diff，列表为空时(该节点的分裂都有contig支持)，该值为0
            worst_cov_support_pair_diff = max(
                (
                    abs(in_capacity[uid] - out_capacity[wid])
                    for (uid, wid) in kept_link.keys() 
                    if (uid, wid) not in contig_support_link.keys()
                ),
                default = 0
            )
            
            if worst_cov_support_pair_diff >  threshold:
                # modified
                has_split_via_cov = True

                logger.info(
                    "worst pair coverage diff greater than 4 delta: {0} > {1}, too uneven, skip: {2}".format(
                        worst_cov_support_pair_diff, threshold, kept_link
                    )
                )
                continue 
        elif threshold_type==2:
            if not(
                all(abs(in_capacity[uid] - out_capacity[wid]) < min(in_capacity[uid],out_capacity[wid]) * 0.15
                    for (uid, wid) in kept_link.keys()  
                    if (uid, wid) not in contig_support_link.keys())
            ):
                logger.info(
                    "having pair coverage diff greater than delta: too uneven, skip"
                )
                continue 
            
        
            
        logger.info("->perform split, all kept links: {0}".format(kept_link))

        split_branches.append(no)
        link2subs = {}
        counter = 0
        #这是针对一个节点进行的处理
        logger.info(f"split node {no}")
        for (uid, wid), (sub_flow) in kept_link.items():
            logger.info("--------> {0} - {1}".format(uid, wid))

            # debug only
            # perform split
            #sub_id为当前node分裂成的节点，node_n -->no*n
            sub_id = no + "*" + str(counter)
            logger.info(f"子节点有{sub_id}")
            counter += 1
            #将分裂的点加入图中
            sub_node = graph_add_vertex(
                graph, simp_node_dict, sub_id, sub_flow, graph.vp.seq[node]
            )
            #将分配的边加入图中
            graph_add_edge( 
                graph,
                simp_edge_dict,
                simp_node_dict[uid],
                sub_node,
                graph.ep.overlap[simp_edge_dict[(uid, no)]],
                sub_flow,
            )

            graph_add_edge(
                graph,
                simp_edge_dict,
                sub_node,
                simp_node_dict[wid],
                graph.ep.overlap[simp_edge_dict[(no, wid)]],
                sub_flow,
            )
            #使用两侧的顶点检索中间点,u->cur->v 
            #link2subs[(u,v)] = cur_id
            link2subs[(uid, wid)] = sub_id

        # keep track of related contig record
        #将原本的contig path信息进行更新(因为原node进行了分裂)

        for cno in support_contigs:
            curr_contig, clen, ccov = contig_dict.pop(cno)
            # modified : 由于contig中存在重复节点，故不能仅考虑单个loc的更新
            locs = [loc for loc, node in enumerate(curr_contig) if node == no]
            if len(locs) > 1:
                for loc in locs:
                    branch_ind = loc
                    uid = curr_contig[branch_ind - 1] if branch_ind > 0 else None
                    wid = (
                        curr_contig[branch_ind + 1]
                        if branch_ind < len(curr_contig) - 1
                        else None
                    )
                    if uid != None and wid != None:
                        # unique mapping
                        #u->cur->v 更新为 u->cur*n->v
                        curr_contig[branch_ind] = link2subs[(uid, wid)]
                        contig_dict[cno] = [curr_contig, clen, ccov]
                    elif uid != None and wid == None:
                        #node位于subpath末尾
                        for (uid2, _), sub_id in link2subs.items():
                            if uid == uid2:
                                curr_contig[branch_ind] = sub_id
                                contig_dict[cno] = [
                                    list(curr_contig),
                                    clen,
                                    ccov,
                                ]
                    else:
                        #node位于subpath首位
                        for (_, wid2), sub_id in link2subs.items():
                            if wid == wid2:
                                curr_contig[branch_ind] = sub_id
                                contig_dict[cno] = [
                                    list(curr_contig),
                                    clen,
                                    ccov,
                                ]
            else:
                branch_ind = locs[0]
                uid = curr_contig[branch_ind - 1] if branch_ind > 0 else None
                wid = (
                    curr_contig[branch_ind + 1]
                    if branch_ind < len(curr_contig) - 1
                    else None
                )
                if uid != None and wid != None:
                    # unique mapping
                    #u->cur->v 更新为 u->cur*n->v
                    curr_contig[branch_ind] = link2subs[(uid, wid)]
                    contig_dict[cno] = [curr_contig, clen, ccov]
                elif uid == None and wid == None:
                    #适用于contig path有多行组成，且这一行仅有一个值的情况
                    for sub_id in link2subs.values():
                        # all possible contigs
                        contig_dict[cno + "$" + str(sub_id.split("*")[-1])] = [
                            [sub_id],
                            len(graph.vp.seq[simp_node_dict[sub_id]]),
                            graph.vp.dp[simp_node_dict[sub_id]],
                        ]
                elif uid != None and wid == None:
                    #node位于subpath末尾
                    for (uid2, _), sub_id in link2subs.items():
                        if uid == uid2:
                            curr_contig[branch_ind] = sub_id
                            contig_dict[cno + "$" + str(sub_id.split("*")[-1])] = [
                                list(curr_contig),
                                clen,
                                ccov,
                            ]
                else:
                    #node位于subpath首位
                    for (_, wid2), sub_id in link2subs.items():
                        if wid == wid2:
                            curr_contig[branch_ind] = sub_id
                            contig_dict[cno + "$" + str(sub_id.split("*")[-1])] = [
                                list(curr_contig),
                                clen,
                                ccov,
                            ]

        
        # remove related edges and vertex, update contig tracker
        for uid in us:
            graph_remove_edge(graph, simp_edge_dict, uid, no)
        for wid in ws:
            if wid == no:
                continue
            graph_remove_edge(graph, simp_edge_dict, no, wid)
        graph_remove_vertex(graph, simp_node_dict, no, logger)
        node_to_contig_dict, _ = contig_map_node(contig_dict)
   
    logger.debug("No of branch be removed: " + str(len(set(split_branches))))
    logger.debug("Split branches: " + list_to_string(set(split_branches)))
    logger.info("done")


    return len(set(split_branches))


def trivial_split(
    graph: Graph,
    simp_node_dict: dict,
    simp_edge_dict: dict,
    logger: Logger,
):
    """
    Split the graph, for any (0|1)->N, N->(0|1) branch, split by forking the 1 edge to N edge.
    """
    logger.info("graph trivial split on NT related vertices..")
    # detect all non-trivial branches right now
    non_trivial_branches = get_non_trivial_branches(graph, simp_node_dict)
    trivial_split_count = 0
    id_mapping = {}
    for id in simp_node_dict.keys():
        id_mapping[id] = set()

    for ntno, ntnode in non_trivial_branches.items():
        if graph.vp.color[ntnode] != "black":
            continue
        logger.debug("Current involving NT branch: {0}".format(ntno))
        for inode in set(ntnode.in_neighbors()):
            if graph.vp.color[inode] != "black":
                continue
            ino = graph.vp.id[inode]
            if ino not in id_mapping:
                id_mapping[ino] = set()
            ines = [ue for ue in inode.in_edges() if graph.ep.color[ue] == "black"]
            outes = [ve for ve in inode.out_edges() if graph.ep.color[ve] == "black"]
            if len(ines) > 1 and len(outes) == 1:
                # n to 1
                logger.debug("{0}, n->1 split right".format(ino))
                graph.vp.color[inode] = "gray"
                graph.ep.color[graph.edge(inode, ntnode)] = "gray"
                s = "A"
                for i in range(len(ines)):
                    ine = ines[i]
                    src = ine.source()
                    
                    snode = graph_add_vertex(
                        graph,
                        simp_node_dict,
                        ino + "*" + chr(ord(s) + i),
                        graph.ep.flow[ine],
                        graph.vp.seq[inode],
                    )
                    graph.ep.color[ine] = "gray"
                    sedge_in = graph_add_edge(
                        graph,
                        simp_edge_dict,
                        src,
                        snode,
                        graph.ep.overlap[ine],
                        graph.ep.flow[ine],
                    )
                    simp_node_dict[graph.vp.id[snode]] = snode
                    simp_edge_dict[
                        (graph.vp.id[sedge_in.source()], graph.vp.id[sedge_in.target()])
                    ] = sedge_in

                    sedge_out = graph_add_edge(
                        graph,
                        simp_edge_dict,
                        snode,
                        ntnode,
                        graph.ep.overlap[graph.edge(inode, ntnode)],
                        graph.ep.flow[ine],
                    )
                    simp_edge_dict[
                        (
                            graph.vp.id[sedge_out.source()],
                            graph.vp.id[sedge_out.target()],
                        )
                    ] = sedge_out
                    id_mapping[ino].add(graph.vp.id[snode])
                trivial_split_count += 1


        for onode in set(ntnode.out_neighbors()):
            if graph.vp.color[onode] != "black":
                continue
            ono = graph.vp.id[onode]
            if ono not in id_mapping:
                id_mapping[ono] = set()
            ines = [ue for ue in onode.in_edges() if graph.ep.color[ue] == "black"]
            outes = [ve for ve in onode.out_edges() if graph.ep.color[ve] == "black"]
            if len(ines) == 1 and len(outes) > 1:
                # 1 to n
                logger.debug("{0}, 1->n split left".format(ono))
                graph.vp.color[onode] = "gray"
                graph.ep.color[graph.edge(ntnode, onode)] = "gray"
                s = "A"
                for i in range(len(outes)):
                    oute = outes[i]
                    tgt = oute.target()
                    snode = graph_add_vertex(
                        graph,
                        simp_node_dict,
                        ono + "*" + chr(ord(s) + i),
                        graph.ep.flow[oute],
                        graph.vp.seq[onode],
                    )
                    graph.ep.color[oute] = "gray"
                    sedge_out = graph_add_edge(
                        graph,
                        simp_edge_dict,
                        snode,
                        tgt,
                        graph.ep.overlap[oute],
                        graph.ep.flow[oute],
                    )
                    simp_node_dict[graph.vp.id[snode]] = snode
                    simp_edge_dict[
                        (
                            graph.vp.id[sedge_out.source()],
                            graph.vp.id[sedge_out.target()],
                        )
                    ] = sedge_out

                    sedge_in = graph_add_edge(
                        graph,
                        simp_edge_dict,
                        ntnode,
                        snode,
                        graph.ep.overlap[graph.edge(ntnode, onode)],
                        graph.ep.flow[oute],
                    )
                    simp_edge_dict[
                        (graph.vp.id[sedge_in.source()], graph.vp.id[sedge_in.target()])
                    ] = sedge_in
                    id_mapping[ono].add(graph.vp.id[snode])
                  
                trivial_split_count += 1



    logger.debug(
        "Total split-ted trivial branch count: {0}".format(trivial_split_count)
    )
    return trivial_split_count, id_mapping


def global_trivial_split(
    graph: Graph, simp_node_dict: dict, simp_edge_dict: dict, logger: Logger
):
    """
    Split the graph, for any (0|1)->N, N->(0|1) branch, split by forking the 1 edge to N edge.
    """
    logger.info("graph trivial split..")

    BOUND_ITER = len(simp_node_dict) ** 2
    has_split = True
    trivial_split_count = 0
    id_mapping = {}
    for id in simp_node_dict.keys():
        id_mapping[id] = set()
    while has_split and trivial_split_count < BOUND_ITER:
        has_split = False
        for id in list(simp_node_dict.keys()):
            node = simp_node_dict[id]
            if graph.vp.color[node] != "black":
                continue
            if id not in id_mapping:
                id_mapping[id] = set()
            ines = [ue for ue in node.in_edges() if graph.ep.color[ue] == "black"]
            outes = [ve for ve in node.out_edges() if graph.ep.color[ve] == "black"]
            if len(ines) == 1 and len(outes) > 1:
                logger.debug(id + " split left")
                graph.vp.color[node] = "gray"
                ine = ines[0]
                src = ine.source()
                graph.ep.color[ine] = "gray"
                s = "A"
                for i in range(len(outes)):
                    oute = outes[i]
                    tgt = oute.target()
                    snode = graph_add_vertex(
                        graph,
                        simp_node_dict,
                        id + "*" + chr(ord(s) + i),
                        graph.ep.flow[oute],
                        graph.vp.seq[node],
                    )
                    graph.ep.color[oute] = "gray"
                    sedge_out = graph_add_edge(
                        graph,
                        simp_edge_dict,
                        snode,
                        tgt,
                        graph.ep.overlap[oute],
                        graph.ep.flow[oute],
                    )
                    simp_node_dict[graph.vp.id[snode]] = snode
                    simp_edge_dict[
                        (
                            graph.vp.id[sedge_out.source()],
                            graph.vp.id[sedge_out.target()],
                        )
                    ] = sedge_out

                    sedge_in = graph_add_edge(
                        graph,
                        simp_edge_dict,
                        src,
                        snode,
                        graph.ep.overlap[ine],
                        graph.ep.flow[oute],
                    )
                    simp_edge_dict[
                        (graph.vp.id[sedge_in.source()], graph.vp.id[sedge_in.target()])
                    ] = sedge_in
                    id_mapping[id].add(graph.vp.id[snode])
                has_split = True
                trivial_split_count += 1
            elif len(ines) > 1 and len(outes) == 1:
                logger.debug(id + " split right")
                graph.vp.color[node] = "gray"
                oute = outes[0]
                tgt = oute.target()
                graph.ep.color[oute] = "gray"
                s = "A"
                for i in range(len(ines)):
                    ine = ines[i]
                    src = ine.source()
                    snode = graph_add_vertex(
                        graph,
                        simp_node_dict,
                        id + "*" + chr(ord(s) + i),
                        graph.ep.flow[ine],
                        graph.vp.seq[node],
                    )
                    graph.ep.color[ine] = "gray"
                    sedge_in = graph_add_edge(
                        graph,
                        simp_edge_dict,
                        src,
                        snode,
                        graph.ep.overlap[ine],
                        graph.ep.flow[ine],
                    )
                    simp_node_dict[graph.vp.id[snode]] = snode
                    simp_edge_dict[
                        (graph.vp.id[sedge_in.source()], graph.vp.id[sedge_in.target()])
                    ] = sedge_in

                    sedge_out = graph_add_edge(
                        graph,
                        simp_edge_dict,
                        snode,
                        tgt,
                        graph.ep.overlap[oute],
                        graph.ep.flow[ine],
                    )
                    simp_edge_dict[
                        (
                            graph.vp.id[sedge_out.source()],
                            graph.vp.id[sedge_out.target()],
                        )
                    ] = sedge_out
                    id_mapping[id].add(graph.vp.id[snode])
                has_split = True
                trivial_split_count += 1
            else:
                None
    if trivial_split_count >= BOUND_ITER:
        logger.warning("Strange topology detected, exit trivial split immediately")
        return None, id_mapping
    else:
        logger.debug("No of trivial branch be removed: " + str(trivial_split_count))
        logger.info("done")
        return trivial_split_count, id_mapping


def edge_cleaning(
    graph: Graph, simp_edge_dict: dict, contig_dict: dict, logger: Logger
):
    """
    Detect the crossing edges and select the confident edges only.
    """
    un_assigned_edge = graph.num_edges()
    assigned = dict.fromkeys(
        [(graph.vp.id[e.source()], graph.vp.id[e.target()]) for e in graph.edges()],
        False,
    )
    _, edge_to_contig_dict = contig_map_node(contig_dict)
    logger.debug("Total edges: " + str(un_assigned_edge))
    # converage iteration
    converage_flag = 0
    while True:
        #如果这个节点的入(出)度为1，则将这两个点（入(出)点和当前点）组成的边设为assigned
        for node in graph.vertices():
            in_d = node.in_degree()
            in_e = []
            for e in node.in_edges():
                if assigned[(graph.vp.id[e.source()], graph.vp.id[e.target()])]:
                    in_d = in_d - 1
                else:
                    in_e.append(e)

            out_d = node.out_degree()
            out_e = []
            for e in node.out_edges():
                if assigned[(graph.vp.id[e.source()], graph.vp.id[e.target()])]:
                    out_d = out_d - 1
                else:
                    out_e.append(e)

            if in_d == 1:
                assigned[
                    (graph.vp.id[in_e[0].source()], graph.vp.id[in_e[0].target()])
                ] = True
                un_assigned_edge = un_assigned_edge - 1
            if out_d == 1:
                assigned[
                    (graph.vp.id[out_e[0].source()], graph.vp.id[out_e[0].target()])
                ] = True
                un_assigned_edge = un_assigned_edge - 1
        #如果一次梳理后un_assigned_edge没有发生变化，则退出循环，否则再进行一次
        if converage_flag == un_assigned_edge:
            break
        else:
            converage_flag = un_assigned_edge

    logger.debug(
        "un-assigned edges after node-weight coverage iteration : {0}".format(
            un_assigned_edge
        )
    )

    for u, v in assigned.keys():
        if not assigned[(u, v)]:
            #有contig path信息指导，将该边设为assigned
            if (u, v) in edge_to_contig_dict:
                logger.debug(
                    "support contig: {0}, force assign".format(
                        edge_to_contig_dict[(u, v)]
                    )
                )
                assigned[(u, v)] = True
            else:
                logger.debug("support contig: None")
    # 如果(u，v)不是assigned，并且(u,z)或(w,v)是assigned,那么就要删除这些交叉的边
    for u, v in assigned.keys():
        if not assigned[(u, v)]:
            force_assign = True
            for w, z in assigned.keys():
                if (u == w or v == z) and assigned[(w, z)]:
                    force_assign = False
                    break
            if not force_assign:
                #修改了simp_edge_dict和graph
                graph.remove_edge(simp_edge_dict.pop((u, v)))
                logger.debug(
                    "intersect unsupported edge: {0} -> {1}, removed".format(u, v)
                )
            else:
                logger.debug("disjoint unsupported edge: {0} -> {1}, kept".format(u, v))
    return assigned


def iter_graph_disentanglement(
    graph: Graph,
    simp_node_dict: dict,
    simp_edge_dict: dict,
    contig_dict: dict,
    has_split_via_cov: bool,
    ref_file: str,
    logger: Logger,
    threshold,
    temp_dir,
):
    BOUND_ITER = len(simp_node_dict) ** 2
    logger.info(f"start disentanglement with threshold : {threshold}")
    it = 0
    total_removed_branch = 0
    num_split = 0
    iterCount = "A"
    use_cov = False
    # for use_cov in [False, True]:
    # for is_prim in [True, False]:  # False
    do_trivial_split = True
    while it < BOUND_ITER:
        #依照contig  path info来对balanced branch进行N-N双射
        #然后将中间点no进行分裂，存为 no*i 
        num_split = balance_split(
            graph,
            simp_node_dict,
            simp_edge_dict,
            contig_dict,
            logger,
            ref_file,
            temp_dir,
            it,
            threshold,
            use_cov,
            has_split_via_cov,
        )
        graph, simp_node_dict, simp_edge_dict = store_reinit_graph(
            graph,
            simp_node_dict,
            simp_edge_dict,
            logger,
            "{0}/gfa/split_graph_L{1}d.gfa".format(temp_dir, iterCount),
        )
        #将简单路径替换为一个点，并使用'&'连接来作为新id，同时更新对应的contig_dict
        simp_path_compactification(
            graph, simp_node_dict, simp_edge_dict, contig_dict, logger
        )
        graph, simp_node_dict, simp_edge_dict = store_reinit_graph(
            graph,
            simp_node_dict,
            simp_edge_dict,
            logger,
            "{0}/gfa/split_graph_L{1}dc.gfa".format(temp_dir, iterCount),
        )

        if num_split > 0:
            do_trivial_split = True
        else:
            #modified
            #仅考虑 balanced split
            if do_trivial_split and use_cov:
                # trivial split nt branch related cases FIXME
                prev_ids = list(simp_node_dict.keys())
                trivial_split_count, id_mapping = trivial_split(
                    graph, simp_node_dict, simp_edge_dict, logger
                )
                logger.debug("my id mapping: {0}".format(id_mapping))
                graph, simp_node_dict, simp_edge_dict = store_reinit_graph(
                    graph,
                    simp_node_dict,
                    simp_edge_dict,
                    logger,
                    "{0}/gfa/split_graph_L{1}dct.gfa".format(temp_dir, iterCount),
                )

                contig_dict_remapping(
                    graph,
                    simp_node_dict,
                    simp_edge_dict,
                    contig_dict,
                    id_mapping,
                    prev_ids,
                    logger,
                )
                simp_path_compactification(
                    graph,
                    simp_node_dict,
                    simp_edge_dict,
                    contig_dict,
                    logger,
                )
                graph, simp_node_dict, simp_edge_dict = store_reinit_graph(
                    graph,
                    simp_node_dict,
                    simp_edge_dict,
                    logger,
                    "{0}/gfa/split_graph_L{1}dctd.gfa".format(temp_dir, iterCount),
                )

        # contig_dup_removed_s(contig_dict, logger)
        #去重加重新计算path_len
        # trim_contig_dict(graph, simp_node_dict, contig_dict, logger)
        # analysis
        total_removed_branch += num_split
        it += 1
        iterCount = chr(ord(iterCount) + 1)
        if num_split == 0:
            if do_trivial_split:
                do_trivial_split = False
            else:
                break

    logger.info("Total non-trivial branches removed: " + str(total_removed_branch))
    non_trivial_branches = get_non_trivial_branches(graph, simp_node_dict)
    logger.info(
        list_to_string(
            non_trivial_branches.keys(),
            "non-trivial branches ({0}) left after paired-end&single-strand links".format(
                len(non_trivial_branches)
            ),
        )
    )

    graph, simp_node_dict, simp_edge_dict = store_reinit_graph(
        graph,
        simp_node_dict,
        simp_edge_dict,
        logger,
        "{0}/gfa/split_graph_final.gfa".format(temp_dir),
    )
    return graph, simp_node_dict, simp_edge_dict


def best_aln_score(graph: Graph, ori, strain, ref_file, temp_dir):
    fname = "{0}/temp_{1}.fa".format(temp_dir, ori)
    pafname = "{0}/temp_{1}_aln.paf".format(temp_dir, ori)
    subprocess.check_call('echo "" > {0}'.format(fname), shell=True)
    with open(fname, "w") as f:
        f.write(">{0}\n".format(ori))
        f.write("{0}\n".format(path_to_seq(graph, strain, "")))
        f.close()
    minimap_api(ref_file, fname, pafname)
    subprocess.check_call("rm {0}".format(fname), shell=True)
    best_aln = []
    with open(pafname, "r") as paf:
        for line in paf.readlines():
            splited = line[:-1].split("\t")
            if len(splited) < 12:
                continue
            best_aln.append(
                [
                    splited[0],
                    int(splited[10]),
                    splited[5],
                    int(splited[10]) - int(splited[9]),
                ]
            )
        paf.close()
    subprocess.check_call("rm {0}".format(pafname), shell=True)
    return best_aln


def filter(node_list : list, edge_list: list,graph_list: list, logger:Logger):
    graph = None
    simp_edge_dict = None
    simp_node_dict = None
    threshold = len(node_list)-1
    while(threshold>=0):
        # 初始化
        cur_graph = graph_list[threshold]
        cur_node_dict = node_list[threshold]
        cur_edge_dict = edge_list[threshold]
        if graph is None:
            graph, simp_node_dict,simp_edge_dict = update_graph(cur_graph, cur_node_dict, cur_edge_dict, None, threshold*2,logger)
        else:
            new_node = list()
            for cur_id , node in cur_node_dict.items():
                is_substring = False
                for id in simp_node_dict.keys():
                    if str(cur_id) in str(id):
                        is_substring = True
                        break
                if is_substring==False and cur_graph.vp.dp[node] > 2* threshold:
                    new_node.append(cur_id)
                    graph_add_vertex(graph,simp_node_dict, cur_id, cur_graph.vp.dp[node])
            for u in new_node:
                for v in new_node:
                    if (u ,v) in cur_edge_dict and graph.ep.color[cur_edge_dict[(u,v)]] =="black":
                        graph_add_edge(graph, simp_edge_dict, u, v, 
                        graph.ep.overlap[cur_edge_dict[(u,v)]],graph.ep.flow[cur_edge_dict[(u,v)]])
        threshold = threshold-1
    
    return graph, simp_node_dict, simp_edge_dict
        
            
            

        
