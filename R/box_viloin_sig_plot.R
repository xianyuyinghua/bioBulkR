#' Draw grouped box or violin plots with pairwise significance annotations
#'
#' Standardize a long-format measurement table, perform all pairwise group
#' comparisons within each feature, and draw a box or violin plot with optional
#' sample points and raw or adjusted p-value annotations.
#'
#' @param data_long A long-format data frame containing feature, group, and
#'   numeric value columns.
#' @param type_col Name of the feature column. Set to `NA` for data containing
#'   only groups and values, without a feature dimension.
#' @param group_col Name of the group column.
#' @param value_col Name of the numeric measurement column.
#' @param test_method Pairwise test: a value beginning with `"wilcox"` uses
#'   [rstatix::pairwise_wilcox_test()]; `"t"` uses
#'   [rstatix::pairwise_t_test()].
#' @param type_level Optional feature order. `NA` uses observed factor order.
#' @param group_level Optional group order. `NA` places `Normal` or `Control`
#'   first when present, then keeps the remaining observed order.
#' @param x_text_angle Numeric angle for x-axis labels.
#' @param add_point Logical; overlay jittered observations.
#' @param point_size,point_alpha,point_width Point size, transparency, and
#'   jitter width.
#' @param group_color Color vector for groups.
#' @param plot_type Plot family. Values beginning with `"box"` select a box
#'   plot; values beginning with `"vi"` select a violin plot.
#' @param diff_show_type Annotation form containing `"sig"` for stars or
#'   `"value"` for numeric p-values.
#' @param diff_show_name Significance source containing `"value"` for raw
#'   p-values or `"adj"` for Bonferroni-adjusted p-values.
#' @param sig_bracket_vjust Vertical justification of annotation text.
#' @param hide_ns Logical; hide non-significant comparisons.
#' @param bracket_size Bracket line width.
#' @param bracket_y Vertical bracket nudge.
#' @param axis_y_title,axis_x_title,legend_title Axis and color-legend titles.
#' @param title_name Optional plot title.
#'
#' @return A list with `plot`, the annotated ggplot object, and `stat`, the
#' pairwise-test table including group pairs, p-values, adjusted p-values,
#' significance labels, and plotting coordinates.
#'
#' @details
#' Input columns are renamed internally to `Type`, `Group`, and `Value`. All
#' pairwise comparisons among factor levels of `Group` are tested separately
#' for each `Type`, with Bonferroni adjustment. Features whose values are all
#' zero are excluded from testing and receive non-significant placeholder
#' rows. For certain constant-group cases, the implementation adds 0.0001 to
#' one value before testing.
#'
#' When no feature column is requested, groups are drawn on the x-axis and the
#' legend is hidden. Otherwise, feature types are placed on the x-axis and
#' groups control color and dodging. `add_point = TRUE` suppresses boxplot
#' outliers and overlays the individual observations.
#'
#' @examples
#' \dontrun{
#' plot_data <- data.frame(
#'   Gene = rep(c("GeneA", "GeneB"), each = 12),
#'   Group = rep(rep(c("Control", "Disease"), each = 6), 2),
#'   Value = c(rnorm(6, 5), rnorm(6, 7), rnorm(6, 4), rnorm(6, 4.5))
#' )
#' result <- box_viloin_sig_plot(
#'   data_long = plot_data,
#'   group_level = c("Control", "Disease"),
#'   test_method = "wilcox",
#'   plot_type = "box",
#'   diff_show_type = "signif",
#'   diff_show_name = "p.adj",
#'   add_point = TRUE
#' )
#' result$plot
#' result$stat
#' }
#'
#' @seealso [ggpubr::ggboxplot()], [ggpubr::ggviolin()],
#'   [ggpubr::stat_pvalue_manual()], [rstatix::pairwise_wilcox_test()]
#' @export

box_viloin_sig_plot <- function(data_long, type_col = "Gene",group_col = "Group",value_col = "Value",test_method = "wilcox",
                                type_level = NA, group_level = NA,x_text_angle = 0,
                                add_point = FALSE,point_size = 1.8,point_alpha = 0.7,point_width = 0.15,
                                group_color = basicR::get_colors(package = "ggsci",name = "jco",number = 5.1),
                                plot_type = "box",show_stat = TRUE,diff_show_type = "sig", # sig/value 
                                diff_show_name = p.value, # p.value/p.adj
                                p_adjust_method = "bonferroni", # c("bonferroni", "holm", "BH", "BY", "none")
                                p_adjust_scope = "group", # c("group", "type", "global", "none")
                                sig_bracket_vjust = 0.7,within_type_step = 0.4,hide_ns = TRUE,bracket_size = 0.8,bracket_y = 0,
                                axis_y_title = "Expression", axis_x_title = NULL,legend_title = "Group",title_name = NULL
                               ){
    # ## 组间差异盒子图或小提琴图
    library(ggplot2)

    p_adjust_method <- match.arg(p_adjust_method, choices = c("bonferroni", "holm", "BH", "BY", "none"))
    p_adjust_scope <- match.arg(p_adjust_scope, choices = c("group", "type", "global", "none"))
    if(!is.logical(show_stat) || length(show_stat) != 1L || is.na(show_stat)){
        stop("show_stat must be TRUE or FALSE")
    }
    
    ###############################################################################################################################
    ################################################ Function ##########################################
    ###############################################################################################################################
    run_type <- function(tp, dat, comps, test_method = "wilcox", y_step = 0.1) {
    
        # 秩和检验、T检验
        type_levels  <- levels(dat$Type)
        group_levels <- levels(dat$Group)
    
        z <- dat %>%
            dplyr::filter(Type == tp, !is.na(Value)) %>%
            dplyr::mutate(
                Type  = factor(Type, levels = type_levels),
                Group = droplevels(factor(Group, levels = group_levels))
            )
    
        if(nrow(z) == 0) return(NULL)
    
        nb <- table(z$Group)
    
        # 当前 Type 实际存在的分组
        groups_now <- group_levels[group_levels %in% names(nb)]
    
        # 保持 my_comparisons 原始顺序
        cmp <- Filter(function(p) {
    
            if(!all(p %in% names(nb))) return(FALSE)
    
            n1 <- nb[[p[1]]]
            n2 <- nb[[p[2]]]
    
            if(grepl("^t$", test_method)){
                n1 >= 2 && n2 >= 2
            }else{
                n1 >= 1 && n2 >= 1
            }
    
        }, comps)
    
        if(length(cmp) == 0) return(NULL)
    
        # ============================================================
        # 统计检验
        # ============================================================
        if(grepl("^wilcox", test_method)){
    
            stat_now <- rstatix::pairwise_wilcox_test(
                z,
                Value ~ Group,
                comparisons = cmp,
                p.adjust.method = "none",
                detailed = FALSE
            )
    
        }else if(grepl("^t$", test_method)){
    
            stat_now <- rstatix::pairwise_t_test(
                z,
                Value ~ Group,
                comparisons = cmp,
                p.adjust.method = "none",
                detailed = FALSE
            )
    
        }else{
            stop("test_method must be 'wilcox' or 't'")
        }
    
        # ============================================================
        # 计算 y.position
        # ============================================================
        stat_now <- stat_now %>%
            rstatix::add_y_position(
                data = z,
                formula = Value ~ Group
            )
    
        # ------------------------------------------------------------
        # 扩大同一 Type 内不同比较之间的垂直间距
        # 第一个不动，后面依次增加 y_step
        # ------------------------------------------------------------
        y0 <- stat_now$y.position[1]
        stat_now$y.position <- y0 + (seq_len(nrow(stat_now)) - 1) * within_type_step
    
        # ============================================================
        # 手动计算 xmin / xmax
        # ============================================================
        x0 <- match(tp, type_levels)
        ng <- length(groups_now)
    
        if(ng == 1){
    
            group_x <- setNames(x0, groups_now)
    
        }else{
    
            dodge_width <- 0.8
    
            offsets <- seq(
                -dodge_width / 2 + dodge_width / (2 * ng),
                 dodge_width / 2 - dodge_width / (2 * ng),
                length.out = ng
            )
    
            group_x <- setNames(
                x0 + offsets,
                groups_now
            )
        }
    
        stat_now <- stat_now %>%
            dplyr::mutate(
                Type = factor(tp, levels = type_levels),
                xmin = unname(group_x[group1]),
                xmax = unname(group_x[group2]),
                groups = paste0(group1, "_vs_", group2),
                .before = 1
            )
    
        as.data.frame(stat_now)
    }
    ###############################################################################################################################
    ##################################################################  main ######################################################
    ###############################################################################################################################
    
    # rename
    if(is.na(type_col)){
        # no Type
        another_cols <- setdiff(colnames(data_long),c(group_col,value_col))
        if(c("Group","Value") %in% another_cols %>% any()){
            data_long <- data_long %>%
                              rename_with(
                                .cols = all_of(another_cols[another_cols %in% c("Group", "Value")]),
                                .fn = ~ paste0(.x, "_raw")
                              )
        }
        data_long <- data_long %>%  dplyr::rename("Group" = group_col,"Value"  = value_col)
        data_long$Type <- factor(rep("", nrow(data_long)))
    }else{
        # Type
        another_cols <- setdiff(colnames(data_long),c(group_col,value_col,value_col))
        if(c("Type","Group","Value") %in% another_cols %>% any()){
            data_long <- data_long %>%
                  rename_with(
                    .cols = all_of(another_cols[another_cols %in% c("Type","Group", "Value")]),
                    .fn = ~ paste0(.x, "_raw")
                  )
        }
        data_long <- data_long %>%  dplyr::rename("Type" = type_col,"Group" = group_col,"Value"  = value_col)

        data_long <- data_long %>% dplyr::filter(!is.na(Group),!is.na(Value))
        data_long$Group <- droplevels(data_long$Group)
        
        # factor
        if(any(is.na(type_level))){
            data_long$Type <- as.factor(data_long$Type)
        }else{
            if( all(type_level %in% unique(data_long$Type)) ){
                data_long$Type <- factor(data_long$Type,levels = type_level)
            }else{
                stop("type_level not match data!")
            } 
        }
    }
    
    # group levels check
    if( length(group_level) == 1 && is.na(group_level) ){
        # no group_level
        if(any(c("Normal", "Control") %in% unique(data_long$Group))){
            normal_name <- intersect(c("Normal", "Control"),unique(data_long$Group))
            group_levels <- c(normal_name,setdiff(unique(data_long$Group),normal_name))
            data_long$Group <- factor(data_long$Group,levels = group_levels)
        }else{
            data_long$Group <- as.factor(data_long$Group)
        }
        
    }else{
        # group_level yes
        if( all(group_level %in% unique(data_long$Group)) ){
            data_long$Group <- factor(data_long$Group,levels = group_level)
        }else{
            stop("group_level not match data!")
        } 
    }
        
    # compare group
    group_present <- levels(data_long$Group)
    n_group <- length(group_present)
    
    if(n_group >= 2){
        my_comparisons <- utils::combn(group_present,2,simplify = FALSE)
    }else{
        my_comparisons <- list()
    }
    
    deleted_types <- data_long %>%
      dplyr::group_by(Type) %>%
      dplyr::summarise(all_zero = all(Value == 0), .groups = "drop") %>%
      dplyr::filter(all_zero) %>%
      dplyr::pull(Type)
    
    filtered_types <- setdiff(unique(data_long$Type),deleted_types)
    
    # 检查数据中是否任意2个分组的值都为0
    zero_status <- data_long %>% dplyr::group_by(Type, Group) %>%
        dplyr::summarise(all_same = dplyr::n_distinct(Value) == 1,.groups = "drop") %>%
        dplyr::group_by(Type) %>%
        dplyr::summarise(any_two_groups_same = sum(all_same, na.rm = TRUE) >= 2,.groups = "drop")
                          
    deleted_types_special <- setdiff(zero_status %>% dplyr::filter(any_two_groups_same) %>% dplyr::pull(Type),deleted_types)
    if( length(deleted_types_special) != 0 ){                                            
        add_location <- lapply(deleted_types_special,function(feature){  which(data_long$Type %in% feature)[1] }) %>% unlist()
        raw_value <- data_long$Value[add_location]
        data_long$Value[add_location] <- raw_value + 0.0001 
    }                                            
    # 获取过滤后的数据
    filtered_data <- data_long %>% filter(Type %in% filtered_types)                                            

    df_mean_deleted <- data_long %>%
      dplyr::filter(Type %in% deleted_types) %>%
      dplyr::group_by(Type) %>%
      dplyr::summarise(mean_value = mean(Value, na.rm = TRUE), .groups = "drop")
                                                
    # sig stat 
    if(length(group_present) >= 2){
        # 有多个比较组
        type_levels <- levels(filtered_data$Type)
        if( grepl("^wilcox",test_method) ){
            stat.test <- purrr::map_dfr(type_levels,
                                        run_type,
                                        dat = filtered_data,
                                        comps = my_comparisons,
                                        test_method = "wilcox",
                                        y_step = within_type_step
                                        )
            
            if(length(deleted_types) != 0){
                add_stat_test <- tidyr::expand_grid(Type = deleted_types,comparison_id = seq_along(my_comparisons)) %>%
                    dplyr::mutate(.y. = "Value",
                                  group1 = sapply(comparison_id, function(i) my_comparisons[[i]][1]),
                                                  group2 = sapply(comparison_id, function(i) my_comparisons[[i]][2])) %>%
                    dplyr::select(-comparison_id)
            
                group_n <- data_long %>% dplyr::count(Type, Group, name = "n")
            
                add_stat_test <- add_stat_test %>%
                    dplyr::left_join(group_n %>% dplyr::rename(group1 = Group, n1 = n),by = c("Type", "group1")) %>%
                    dplyr::left_join(group_n %>% dplyr::rename(group2 = Group, n2 = n),by = c("Type", "group2")) %>%
                    dplyr::left_join(df_mean_deleted,by = "Type") %>%
                    dplyr::mutate(statistic = mean_value,p = NA_real_,p.adj = NA_real_,p.adj.signif = "ns") %>%
                    dplyr::select(Type, .y., group1, group2,n1, n2, statistic,p, p.adj, p.adj.signif)
            
                stat.test <- dplyr::bind_rows(stat.test, add_stat_test)
            }
        }else if(grepl("^t$",test_method)){
            stat.test <- purrr::map_dfr(type_levels,
                                        run_type,
                                        dat = filtered_data,
                                        comps = my_comparisons,
                                        test_method = "t",
                                        y_step = within_type_step
                                        )
            
            if(length(deleted_types) != 0){
                add_stat_test <- tidyr::expand_grid(Type = deleted_types,comparison_id = seq_along(my_comparisons)) %>%
                    dplyr::mutate(.y. = "Value",group1 = sapply(comparison_id, function(i) my_comparisons[[i]][1]),
                                                                group2 = sapply(comparison_id, function(i) my_comparisons[[i]][2])) %>%
                    dplyr::select(-comparison_id)
            
                group_n <- data_long %>% dplyr::count(Type, Group, name = "n")
            
                add_stat_test <- add_stat_test %>% 
                    dplyr::left_join(group_n %>% dplyr::rename(group1 = Group, n1 = n),by = c("Type", "group1")) %>%
                    dplyr::left_join(group_n %>% dplyr::rename(group2 = Group, n2 = n),by = c("Type", "group2")) %>%
                    dplyr::mutate(p = NA_real_,p.signif = "ns",p.adj = NA_real_,p.adj.signif = "ns") %>%
                    dplyr::select(Type, .y., group1, group2,n1, n2,p, p.signif,p.adj, p.adj.signif)
            
                stat.test <- dplyr::bind_rows(stat.test, add_stat_test)
            }
            
        }else{
            stop("method no matched!")
        }
            
    }else{
        # 只有1个组
        stat.test <- data.frame()
        
    }
    

    # ============================================================
    # 添加显著性以及显著性坐标
    # ============================================================
    
    # x轴变量不应该依赖 stat.test 是否为空
    if(is.na(type_col)){x_name <- "Group"}else{x_name <- "Type"}
    
    # 只有确实存在统计结果时，才继续处理显著性
    if(nrow(stat.test) > 0){
        # ============================================================
        # 根据指定校正方法和校正范围计算校正P值
        # ============================================================
        stat.test <- stat.test %>% dplyr::ungroup()

        # NA为未获得有效P值的检验，不纳入校正数量
        adjust_p <- function(p, method){
            valid <- !is.na(p)
            result <- rep(NA_real_, length(p))
            result[valid] <- stats::p.adjust(p[valid], method = method)
            result
        }

        if(p_adjust_method == "none" || p_adjust_scope == "none"){
            # 不校正
            stat.test$p.adj <- stat.test$p
        }else if(p_adjust_scope == "group"){
            # 同一类型内部的组间比较校正
            stat.test <- stat.test %>%
                dplyr::group_by(Type) %>%
                dplyr::mutate(p.adj = adjust_p(p, p_adjust_method)) %>%
                dplyr::ungroup()
        }else if(p_adjust_scope == "type"){
            # 相同比较组的不同类型之间校正
            stat.test <- stat.test %>%
                dplyr::group_by(group1, group2) %>%
                dplyr::mutate(p.adj = adjust_p(p, p_adjust_method)) %>%
                dplyr::ungroup()
        }else if(p_adjust_scope == "global"){
            # 所有类型及组间比较统一校正
            stat.test$p.adj <- adjust_p(stat.test$p, p_adjust_method)
        }

        # 计算原始P值及校正P值的显著性
        p_to_signif <- function(p){
            dplyr::case_when(is.na(p)  ~ "ns",
                             p < 0.001 ~ "***",
                             p < 0.01  ~ "**",
                             p < 0.05  ~ "*",
                             TRUE      ~ "ns")
        }

        stat.test$p.signif <- p_to_signif(stat.test$p)
        stat.test$p.adj.signif <- p_to_signif(stat.test$p.adj)

        # 添加显著性位置
        if(!"y.position" %in% names(stat.test)) stat.test$y.position <- NA_real_
        if(!"xmin" %in% names(stat.test)) stat.test$xmin <- NA_real_
        if(!"xmax" %in% names(stat.test)) stat.test$xmax <- NA_real_
        if(x_name == "Group"){
            stat.test$xmin <- match(stat.test$group1, group_present)
            stat.test$xmax <- match(stat.test$group2, group_present)
    
            stat.test <- as.data.frame(stat.test)
    
            stat.test$groups <- paste0(stat.test$group2,"_vs_",stat.test$group1)
    
        }else{
            stat.test <- as.data.frame(stat.test)
        }
    }
                        
    # plot
    if(add_point){outlier_shape = NA}else{outlier_shape = 19}
                                   
    if(grepl("^box", plot_type)){
        # Boxplot
        p1 <- ggpubr::ggboxplot(data_long,
                                x = x_name,
                                y = "Value",
                                width = 0.6,
                                color = "Group",
                                palette = "jco",
                                bxp.errorbar = FALSE,
                                bxp.errorbar.width = 0.5,
                                size = 0.5,
                                outlier.shape = outlier_shape,
                                legend = "right"
                            ) +
            labs(y = axis_y_title,x = axis_x_title,color = legend_title)
        
    }else if(grepl("^vi", plot_type)){
        # Violin
        if(x_name == "Group"){
            p1 <- ggplot(data_long,aes(x = Group,y = Value,fill = Group,color = Group)) +
            geom_violin(width = 0.9,scale = "width",trim = TRUE,adjust = 2,linewidth = 0.5)
        }else{
            p1 <- ggplot(data_long,aes(x = Type,y = Value,fill = Group,color = Group,group = interaction(Type, Group))) +
            geom_violin(position = position_dodge(width = 0.8),width = 0.9,scale = "width",trim = TRUE,adjust = 2,linewidth = 0.5)
        }
        p1 <- p1 + labs(y = axis_y_title,x = axis_x_title,fill = legend_title,color = legend_title)
        
    }else{
        stop("不支持的 plot_type")
    }
                                                
      
    # 是否加散点                               
    if (add_point) {
        if (x_name == "Group") {
            p1 <- p1 +
                geom_jitter(
                    aes(x = Group, y = Value, color = Group),
                    width = point_width,
                    size = point_size,
                    alpha = point_alpha
                )
        } else {
            p1 <- p1 +
                geom_jitter(
                    aes(x = Type, y = Value, color = Group),
                    position = position_jitterdodge(
                        jitter.width = point_width,
                        dodge.width = 0.8
                    ),
                    size = point_size,
                    alpha = point_alpha
                )
        }
    }
    # 是否显示图例
    if(x_name == "Group"){
        p1 <- p1 + theme(legend.position = "none")
    }
    
    # 设置x text 角度
    if(x_text_angle == 0){
        vjust_value = 0.5   
        hjust_value = 0.5 
    }else if(x_text_angle == 90){
        vjust_value = 0.5
        hjust_value = 1
    }else{
        vjust_value = 1
        hjust_value = 1 
    }
        
  p1 <- p1 + labs(title = title_name)
  p1 <- p1 + theme_classic(base_size = 17) 
  p1 <- p1 + theme(panel.background = element_blank(),
                   panel.grid = element_blank(),
                   plot.background = element_blank(),
                   axis.text.x = element_text(angle = x_text_angle, vjust = vjust_value, hjust = hjust_value,face = "bold",size = 17),
                   axis.title = element_text(face = "bold", size = 20),
                   axis.ticks = element_line(linewidth = 0.7),
                   axis.line = element_line(linewidth = 0.7),
                   legend.title = element_text(face = "bold"),
                   plot.title = element_text(hjust = 0.5,vjust = 1,face = "bold", size = 18),
                   plot.margin = ggplot2::margin(t = 10,r = 5,b = 0,l = 5,unit = "mm")
                  )
    if(is.na(type_col)){
        p1 <- p1 + theme(axis.ticks.x = element_blank())
    }

    # 颜色                               
    if(grepl("^vi", plot_type)){
        # violn
        if(is.null(group_color) || any(is.na(group_color))){
            group_color <- basicR::get_colors(number = 10.1,package = "ggsci",name = "jco")
        }
        p1 <- p1 + scale_color_manual(values = group_color,name = legend_title)
        p1 <- p1 + scale_fill_manual(values = group_color,name = legend_title)
    }else if(grepl("^box", plot_type)){
        # box 
        if(!is.null(group_color) && !any(is.na(group_color))){
            p1 <- p1 + scale_color_manual(values = group_color,name = legend_title)
        }
    }  
                                   
    # 显示显著性
    if(grepl("sig",diff_show_type)){
        lable_suffix <- ".signif"
    }else if(grepl("value",diff_show_type)){
        lable_suffix <- ""
    }

    # if(p_adjust_method == "none" || p_adjust_scope == "none"){
    #     lable_pre <- "p"
    # }else{
    #     lable_pre <- "p.adj"
    # }
    if(is.null(diff_show_name)){
        if(p_adjust_method == "none" || p_adjust_scope == "none"){
            lable_pre <- "p"
        }else{
            lable_pre <- "p.adj"
        }
    }else{
        diff_show_name <- match.arg(diff_show_name, choices = c("p.value", "p.adj"))
        lable_pre <- ifelse(diff_show_name == "p.value", "p", "p.adj")
    }

    label_show <- paste0(lable_pre,lable_suffix)
    signif_show <- paste0(lable_pre,".signif")
        
    if(show_stat && nrow(stat.test) > 0){
        stat.test_plot <- stat.test %>% dplyr::filter(!is.na(y.position),
                                                      is.finite(y.position),
                                                      !is.na(group1),
                                                      !is.na(group2)
                                                     )
        if(nrow(stat.test_plot) > 0){
            # 数值P值统一保留3位小数，仅修改绘图标签
            if(grepl("value", diff_show_type)){
                stat.test_plot$p.label <- sprintf("%.3f", stat.test_plot[[lable_pre]])
                label_show <- "p.label"
            }

            stat_sig <- stat.test_plot %>% dplyr::filter(.data[[signif_show]] != "ns", !is.na(.data[[lable_pre]]))
            stat_ns <- stat.test_plot %>% dplyr::filter(.data[[signif_show]] == "ns", !is.na(.data[[lable_pre]]))
            
            if(nrow(stat_sig) > 0){
                # **
                p1 <- p1 +
                    ggpubr::stat_pvalue_manual(
                        stat_sig,
                        label = label_show,
                        step.increase = 0,
                        hide.ns = FALSE,
                        tip.length = 0,
                        vjust = sig_bracket_vjust + ifelse(grepl("sig", diff_show_type), 0.5, 0),
                        bracket.size = bracket_size,
                        bracket.nudge.y = bracket_y,
                        size = ifelse(grepl("sig", diff_show_type), 6.5, 4.5)
                    )
            }
            
            if(nrow(stat_ns) > 0 && !hide_ns){
                # ns
                p1 <- p1 +
                    ggpubr::stat_pvalue_manual(
                        stat_ns,
                        label = label_show,
                        step.increase = 0,
                        hide.ns = FALSE,
                        tip.length = 0,
                        vjust = sig_bracket_vjust,
                        bracket.size = bracket_size,
                        bracket.nudge.y = bracket_y,
                        size = 4.5
                    )
            }
        }
    } 
        
    return(list(plot = p1, stat = stat.test))
}
