#!/usr/bin/env python3

from utils.VStrains_Utilities import *
from utils.VStrains_Preprocess import (
    graph_simplification,
    reindexing,
    threshold_estimation,
)
from utils.VStrains_IO import (
    graph_to_gfa,
    flipped_gfa_to_graph,
    gfa_to_graph,
    contig_dict_to_path,
    contig_dict_to_fasta,
    spades_paths_parser,
    process_pe_info,
    store_reinit_graph,
)
from utils.VStrains_Decomposition import *
from utils.VStrains_Extension import path_extension, best_matching
import os
import sys
import numpy as np
import math


def run(args, logger):
    TEMP_DIR = args.output_dir

    logger.info("VStrains-SPAdes started")

    logger.info(">>>STAGE: parsing graph and contigs")

    #通过gfa文件构建一个简化后的图(每个节点仅对应一个方向)
    #simp_node_dict[seg_no] = v_pos(v_neg)
    #simp_edge_dict[(graph.vp.id[e.source()], graph.vp.id[e.target()])] = e
    graph, simp_node_dict, simp_edge_dict = gfa_to_graph(args.gfa_file, logger)

    #将图中的黑色节点和黑色边按照gfa格式存储为临时文件
    #虽然simp_edge_dict不记录ori,但是写入文件时会默认赋予两个+

    """
    gfa.write(
                "L\t{0}\t{1}\t{2}\t{3}\t{4}M\n".format(
                    u, "+", v, "+", graph.ep.overlap[e]
                )
            )
    """
    graph_to_gfa(
        graph,
        simp_node_dict,
        simp_edge_dict,
        logger,
        "{0}/gfa/graph_L0.gfa".format(TEMP_DIR),
    )
    #从gfa文件中原封不动地读取图（会丢弃，两端顶点方向不一致的边）
    graph0, simp_node_dict0, simp_edge_dict0 = flipped_gfa_to_graph(
        "{0}/gfa/graph_L0.gfa".format(TEMP_DIR), logger
    )
    # debug only
    # for no in simp_node_dict0.keys():
    #     logger.info(f"node {no}")
    # for (u,v) in simp_edge_dict0.keys():
    #     logger.info(f"edge({u}, {v})")


    #将原本组装图中节点的id映射到0-n，然后将上述simp_dict中的key(原本组装图中节点的id)改为映射后的id
    #这一转换(原id-->现id)通过idx_mapping来记录
    #simp_dicto[现id] = node or edge
    graph0, simp_node_dict0, simp_edge_dict0, idx_mapping = reindexing(
        graph0, simp_node_dict0, simp_edge_dict0
    )

    # debug only
    for no in idx_mapping.keys():
        logger.info(f"mapping {no} to {idx_mapping[no]}")


    graph_to_gfa(
        graph0,
        simp_node_dict0,
        simp_edge_dict0,
        logger,
        "{0}/gfa/graph_L0r.gfa".format(TEMP_DIR),
    )

    # cut-off coverage, graph preprocess parameter
    #设置 min_cov
    THRESHOLD = 0
    if args.min_cov != None:
        THRESHOLD = args.min_cov
        logger.info("user-defined node minimum coverage: {0}".format(THRESHOLD))
    else:
        THRESHOLD = threshold_estimation(graph0, logger, TEMP_DIR)
        logger.info("computed node minimum coverage: {0}".format(THRESHOLD))

    contig_dict, contig_info = spades_paths_parser(
        graph0,
        simp_node_dict0,
        simp_edge_dict0,
        idx_mapping,
        logger,
        args.path_file,
        args.min_len,
        THRESHOLD,
    )
    
    copy_contig_dict = {}
    for cno, [contig, clen, ccov] in contig_dict.items():
        copy_contig_dict[cno] = [list(contig), clen, ccov]
    # debug only
    contig_dict_to_path(contig_dict, "{0}/tmp/init_contigs.paths".format(TEMP_DIR))
    contig_dict_to_fasta(
        graph0,
        simp_node_dict0,
        contig_dict,
        "{0}/tmp/init_contigs.fasta".format(TEMP_DIR),
    )

    # debug only
    logger.info(">>>STAGE: preprocess")
    #删除cov不符合条件的节点以及与他相邻的边
    graph_simplification(
        graph0, simp_node_dict0, simp_edge_dict0, None, logger, THRESHOLD
    )
    graph_to_gfa(
        graph0,
        simp_node_dict0,
        simp_edge_dict0,
        logger,
        "{0}/gfa/s_graph_L1.gfa".format(TEMP_DIR),
    )
    graph1, simp_node_dict1, simp_edge_dict1 = flipped_gfa_to_graph(
        "{0}/gfa/s_graph_L1.gfa".format(TEMP_DIR), logger
    )


    # filter out contig that contains erroroness nodes
    # 将contig_dict中cov不符合条件的节点删除
    for cno, [contig, _, _] in list(contig_dict.items()):
        if any([c not in simp_node_dict1 for c in contig]):
            contig_dict.pop(cno)
            logger.debug("unreliable contig with low coverage: {0}".format(cno))

    # get graph kmer size
    ksize = graph1.ep.overlap[list(graph1.edges())[0]] if graph1.num_edges() > 0 else 0
    logger.info("graph kmer size: {0}".format(ksize))

     #修改了simp_edge_dict和graph,将入(出)度为1的点构成的边和有contig_path info支持的边设为assigned
     #将其他和这些assigned的边交叉的边删除
    edge_cleaning(graph1, simp_edge_dict1, contig_dict, logger)

    graph2, simp_node_dict2, simp_edge_dict2 = store_reinit_graph(
        graph1,
        simp_node_dict1,
        simp_edge_dict1,
        logger,
        "{0}/gfa/es_graph_L2.gfa".format(TEMP_DIR),
    )

    contig_dict_to_path(contig_dict, "{0}/tmp/pre_contigs.paths".format(TEMP_DIR))
    contig_dict_to_fasta(
        graph2,
        simp_node_dict2,
        contig_dict,
        "{0}/tmp/pre_contigs.fasta".format(TEMP_DIR),
    )


    # split the branches using link information
    most_abundant = None
    max_mass = 0
    for node in graph2.vertices():
        mass = graph2.vp.dp[node] * len(graph2.vp.seq[node])
        if max_mass < mass:
            max_mass = mass
            most_abundant = node
    if most_abundant == None:
        logger.info(f"most_abundant node is None, abnormal termination!")
        return 1
    max_threshold =   graph2.vp.dp[most_abundant]
    Iter_times = math.ceil(max_threshold)
    logger.info(f"Iteration {Iter_times} times with max threshold {max_threshold}")
    has_split_via_cov = False

    node_list = list()
    edge_list = list()
    graph_list = list()

    for threshold in np.linspace(1, max_threshold, Iter_times):
        graphf, simp_node_dictf, simp_edge_dictf = iter_graph_disentanglement(
            graph2,
            simp_node_dict2,
            simp_edge_dict2,
            contig_dict,
            has_split_via_cov,
            args.ref_file,
            logger,
            # modified ： 提高thresold
            threshold,
            TEMP_DIR,
        )
        #modified 存储每次迭代时的结果
        graph_list.append(graphf)
        node_list.append(simp_edge_dictf)
        edge_list.append(simp_edge_dictf)

        graph2,simp_node_dict2,simp_edge_dict2 = update_graph(graphf, simp_node_dictf, simp_edge_dictf,contig_dict,threshold,logger)

       # if(has_split_via_cov == False): 
        #    logger.info(f"no more trivial node can be split by coverage")
         #   break
       # has_split_via_cov = True

    graphf,simp_node_dictf,simp_edge_dictf = filter(node_list,edge_list, graph_list,logger)


    contig_dict_to_path(contig_dict, "{0}/tmp/post_contigs.paths".format(TEMP_DIR))
    contig_dict_to_fasta(
        graphf,
        simp_node_dictf,
        contig_dict,
        "{0}/tmp/post_contigs.fasta".format(TEMP_DIR),
    )

    
    logger.info(">>>STAGE: contig path extension")

    # # refine partial links using best match
    # full_link = best_matching(
    #     graphf, simp_node_dictf, simp_edge_dictf, contig_dict,logger
    # )

    # update graph coverage on non-trivial branch, maximize
    increment_nt_branch_coverage(graphf, simp_node_dictf, logger)

    graph_to_gfa(
        graphf,
        simp_node_dictf,
        simp_edge_dictf,
        logger,
        "{0}/gfa/split_graph_final.gfa".format(TEMP_DIR),
    )

  
    logger.info("VStrains-SPAdes finished")
    return 0
