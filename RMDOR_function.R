#' 计算RMDOR（限制平均反应持续时间）及其组间比较
#'
#' @param data 数据集
#' @param tau 数值，可选参数，指定截断时间点。如果为NULL，则使用默认截断时间点
#' @param arm_var 字符，分组变量名（0/1）（默认："ARMN"）
#' @param t2prog_var 字符，无进展生存时间变量名（默认："AVAL_PFS"）
#' @param status_prog_var 字符，无进展生存事件变量名（默认："EVENT_PFS"）
#' @param t2resp_var 字符，治疗响应时间变量名（默认："AVAL_TTR"）
#' @param status_resp_var 字符，治疗响应事件变量名（默认："EVENT_ORR"）
#' @param arm1_value 试验组在分组变量中的取值，默认为1
#' @param arm0_value 对照组在分组变量中的取值，默认为0
#'
#' @return 包含RMDOR分析结果的列表
#'
#' @examples
#' # 使用示例
#' result <- calc_RMDOR(data, tau = 12)
#' print(result)
#'
#' @export
calc_RMDOR <- function(data, tau = NULL, 
                       arm_var = "ARMN",
                       t2prog_var = "AVAL_PFS", 
                       status_prog_var = "EVENT_PFS",
                       t2resp_var = "AVAL_TTR", 
                       status_resp_var = "EVENT_ORR",
                       arm1_value = 1, arm0_value = 0) {
  
  # 参数检查
  required_vars <- c(arm_var, t2prog_var, status_prog_var, t2resp_var, status_resp_var)
  if (!all(required_vars %in% names(data))) {
    stop("数据集中缺少必要的变量。需要: ", paste(required_vars, collapse = ", "))
  }
  
  # 提取试验组和对照组数据
  data_arm1 <- data[data[[arm_var]] == arm1_value, ]
  data_arm0 <- data[data[[arm_var]] == arm0_value, ]
  
  # 检查两组是否有数据
  if (nrow(data_arm1) == 0) {
    stop("试验组数据为空，请检查", arm_var, "变量取值")
  }
  if (nrow(data_arm0) == 0) {
    stop("对照组数据为空，请检查", arm_var, "变量取值")
  }
  
  # 函数：计算RMDOR及其95%CI
  calc_rmdor_ci <- function(fit) {
    est <- fit$meandor.est
    se <- fit$meandor.se
    ci_lower <- est - 1.96 * se
    ci_upper <- est + 1.96 * se
    z_value <- est / se
    p_value <- 2 * (1 - pnorm(abs(z_value)))
    return(c(estimate = est, se = se, z = z_value, p_value = p_value,
             ci_lower = ci_lower, ci_upper = ci_upper))
  }
  
  # 函数：计算组间比较
  calc_comparison <- function(fit1, fit0) {
    # 差值比较
    diff_est <- fit1$meandor.est - fit0$meandor.est
    diff_se <- sqrt(fit1$meandor.se^2 + fit0$meandor.se^2)
    diff_ci_lower <- diff_est - 1.96 * diff_se
    diff_ci_upper <- diff_est + 1.96 * diff_se
    diff_z <- diff_est / diff_se
    diff_p <- 2 * (1 - pnorm(abs(diff_z)))
    
    # 比值比较
    ratio_est <- fit1$meandor.est / fit0$meandor.est
    ratio_log_se <- sqrt((fit1$meandor.se^2 / fit1$meandor.est^2) + 
                           (fit0$meandor.se^2 / fit0$meandor.est^2))
    ratio_ci_lower <- ratio_est * exp(-1.96 * ratio_log_se)
    ratio_ci_upper <- ratio_est * exp(1.96 * ratio_log_se)
    ratio_z <- log(ratio_est) / ratio_log_se
    ratio_p <- 2 * (1 - pnorm(abs(ratio_z)))
    
    return(list(
      difference = c(estimate = diff_est, se = diff_se, z = diff_z, p_value = diff_p,
                     ci_lower = diff_ci_lower, ci_upper = diff_ci_upper),
      ratio = c(estimate = ratio_est, se_log = ratio_log_se, z = ratio_z, p_value = ratio_p,
                ci_lower = ratio_ci_lower, ci_upper = ratio_ci_upper)
    ))
  }
  
  # 函数：根据规则确定合适的tau
  determine_proper_tau <- function(fit1, fit0) {
    # 获取两组各自的tau
    tau1 <- fit1$time.truncation
    tau0 <- fit0$time.truncation
    
    # 根据规则确定共同tau：
    # 这里简化处理：使用两组tau的最小值作为保守选择
    proper_tau <- min(tau1, tau0)
    
    message("试验组tau: ", tau1, ", 对照组tau: ", tau0, ", 选择共同tau: ", proper_tau)
    return(proper_tau)
  }
  
  # 1. 计算最大tau下的RMDOR（单组）
  message("计算最大tau下的RMDOR...")
  fit1_maxtau <- mduration(
    t2PROGRESSION = data_arm1[[t2prog_var]],
    STATUS_PROGRESSION = data_arm1[[status_prog_var]],
    t2RESPONSE = data_arm1[[t2resp_var]],
    STATUS_RESPONSE = data_arm1[[status_resp_var]]
  )
  
  fit0_maxtau <- mduration(
    t2PROGRESSION = data_arm0[[t2prog_var]],
    STATUS_PROGRESSION = data_arm0[[status_prog_var]],
    t2RESPONSE = data_arm0[[t2resp_var]],
    STATUS_RESPONSE = data_arm0[[status_resp_var]]
  )
  
  # 2. 确定用于组间比较的tau
  if (is.null(tau)) {
    # 使用规则确定合适的tau
    tau_comparison <- determine_proper_tau(fit1_maxtau, fit0_maxtau)
    message("未指定tau，使用规则确定的tau: ", tau_comparison)
  } else {
    # 检查指定的tau是否合理
    max_available_tau <- min(fit1_maxtau$time.truncation, fit0_maxtau$time.truncation)
    if (tau > max_available_tau) {
      tau_comparison <- max_available_tau
      message("指定的tau超过可观测范围，使用最大可用tau: ", tau_comparison)
    } else {
      tau_comparison <- tau
      message("使用指定的tau: ", tau_comparison)
    }
  }
  
  # 3. 计算指定tau下的RMDOR（单组）
  message("计算指定tau下的RMDOR...")
  fit1_fixedtau <- mduration(
    t2PROGRESSION = data_arm1[[t2prog_var]],
    STATUS_PROGRESSION = data_arm1[[status_prog_var]],
    t2RESPONSE = data_arm1[[t2resp_var]],
    STATUS_RESPONSE = data_arm1[[status_resp_var]],
    time.max = tau_comparison
  )
  
  fit0_fixedtau <- mduration(
    t2PROGRESSION = data_arm0[[t2prog_var]],
    STATUS_PROGRESSION = data_arm0[[status_prog_var]],
    t2RESPONSE = data_arm0[[t2resp_var]],
    STATUS_RESPONSE = data_arm0[[status_resp_var]],
    time.max = tau_comparison
  )
  
  # 4. 计算结果整理
  results <- list(
    # 单组结果
    arm1_maxtau = calc_rmdor_ci(fit1_maxtau),
    arm0_maxtau = calc_rmdor_ci(fit0_maxtau),
    arm1_fixedtau = calc_rmdor_ci(fit1_fixedtau),
    arm0_fixedtau = calc_rmdor_ci(fit0_fixedtau),
    
    # 组间比较结果
    maxtau_comparison = calc_comparison(fit1_maxtau, fit0_maxtau),
    fixedtau_comparison = calc_comparison(fit1_fixedtau, fit0_fixedtau),
    
    # 使用的tau信息
    tau_info = list(
      arm1_maxtau = fit1_maxtau$time.truncation,
      arm0_maxtau = fit0_maxtau$time.truncation,
      comparison_tau = tau_comparison
    ),
    
    # 变量名信息（便于追溯）
    variable_info = list(
      arm_var = arm_var,
      t2prog_var = t2prog_var,
      status_prog_var = status_prog_var,
      t2resp_var = t2resp_var,
      status_resp_var = status_resp_var,
      arm1_value = arm1_value,
      arm0_value = arm0_value
    ),
    
    # 原始拟合对象（供高级用户使用）
    fits = list(
      fit1_maxtau = fit1_maxtau,
      fit0_maxtau = fit0_maxtau,
      fit1_fixedtau = fit1_fixedtau,
      fit0_fixedtau = fit0_fixedtau
    )
  )
  
  # 设置类属性以便自定义打印方法
  class(results) <- "rmdor_results"
  
  return(results)
}

#' 打印RMDOR结果的简便方法
#'
#' @param x calc_RMDOR函数返回的结果对象
#' @param digits 显示的小数位数，默认为3
#' @param z_digits Z值显示的小数位数，默认为3
#' @param ... 其他参数
#'
#' @export
print.rmdor_results <- function(x, digits = 3, z_digits = 3, ...) {
  cat("RMDOR分析结果\n")
  cat("=============\n\n")
  
  # 显示tau信息
  cat("时间点信息:\n")
  cat("- 试验组最大tau:", round(x$tau_info$arm1_maxtau, digits), "\n")
  cat("- 对照组最大tau:", round(x$tau_info$arm0_maxtau, digits), "\n")
  cat("- 比较使用tau:", round(x$tau_info$comparison_tau, digits), "\n\n")
  
  # 格式化函数
  format_ci <- function(est, lower, upper, digits) {
    sprintf(paste0("%.", digits, "f (%.", digits, "f~%.", digits, "f)"), 
            est, lower, upper)
  }
  
  format_stat <- function(est, z, p, digits, z_digits) {
    ci_str <- format_ci(est, est - 1.96 * (est/z), est + 1.96 * (est/z), digits)
    p_str <- ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
    z_str <- sprintf(paste0("%.", z_digits, "f"), z)
    paste0(ci_str, ", Z=", z_str, ", p=", p_str)
  }
  
  format_comparison <- function(comp, type, digits, z_digits) {
    if (type == "difference") {
      est <- comp$difference["estimate"]
      z <- comp$difference["z"]
      p <- comp$difference["p_value"]
      ci_lower <- comp$difference["ci_lower"]
      ci_upper <- comp$difference["ci_upper"]
    } else {
      est <- comp$ratio["estimate"]
      z <- comp$ratio["z"]
      p <- comp$ratio["p_value"]
      ci_lower <- comp$ratio["ci_lower"]
      ci_upper <- comp$ratio["ci_upper"]
    }
    
    ci_str <- format_ci(est, ci_lower, ci_upper, digits)
    p_str <- ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
    z_str <- sprintf(paste0("%.", z_digits, "f"), z)
    paste0(ci_str, ", Z=", z_str, ", p=", p_str)
  }
  
  format_p <- function(p) {
    ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
  }
  
  # 单组结果
  cat("单组RMDOR估计:\n")
  cat("试验组(最大tau):", format_stat(x$arm1_maxtau["estimate"], 
                                 x$arm1_maxtau["z"], 
                                 x$arm1_maxtau["p_value"], digits, z_digits), "\n")
  cat("对照组(最大tau):", format_stat(x$arm0_maxtau["estimate"], 
                                 x$arm0_maxtau["z"], 
                                 x$arm0_maxtau["p_value"], digits, z_digits), "\n")
  cat("试验组(指定tau):", format_stat(x$arm1_fixedtau["estimate"], 
                                 x$arm1_fixedtau["z"], 
                                 x$arm1_fixedtau["p_value"], digits, z_digits), "\n")
  cat("对照组(指定tau):", format_stat(x$arm0_fixedtau["estimate"], 
                                 x$arm0_fixedtau["z"], 
                                 x$arm0_fixedtau["p_value"], digits, z_digits), "\n\n")
  
  # 组间比较
  cat("组间比较(最大tau, τ=", round(x$tau_info$arm1_maxtau, digits), "):\n", sep = "")
  cat("- 差值:", format_comparison(x$maxtau_comparison, "difference", digits, z_digits), "\n")
  cat("- 比值:", format_comparison(x$maxtau_comparison, "ratio", digits, z_digits), "\n\n")
  
  cat("组间比较(指定tau, τ=", round(x$tau_info$comparison_tau, digits), "):\n", sep = "")
  cat("- 差值:", format_comparison(x$fixedtau_comparison, "difference", digits, z_digits), "\n")
  cat("- 比值:", format_comparison(x$fixedtau_comparison, "ratio", digits, z_digits), "\n")
}

#' 从RMDOR结果中提取特定组件
#'
#' 这个辅助函数用于从RMDOR分析结果中提取特定的组件，便于进一步分析或自定义报告。
#'
#' @param results calc_RMDOR函数返回的结果对象
#' @param component 要提取的组件名称，可选值包括：
#'   \itemize{
#'     \item \code{arm1_maxtau}: 试验组在最大tau下的RMDOR估计值及其置信区间
#'     \item \code{arm0_maxtau}: 对照组在最大tau下的RMDOR估计值及其置信区间
#'     \item \code{arm1_fixedtau}: 试验组在指定tau下的RMDOR估计值及其置信区间
#'     \item \code{arm0_fixedtau}: 对照组在指定tau下的RMDOR估计值及其置信区间
#'     \item \code{maxtau_comparison}: 最大tau下的组间比较结果（差值和比值）
#'     \item \code{fixedtau_comparison}: 指定tau下的组间比较结果（差值和比值）
#'     \item \code{tau_info}: 使用的tau信息
#'     \item \code{variable_info}: 变量名信息
#'     \item \code{fits}: 原始拟合对象（供高级用户使用）
#'   }
#'
#' @return 指定的结果组件
#' @examples
#' # 提取试验组在最大tau下的结果
#' arm1_result <- get_rmdor_component(results, "arm1_maxtau")
#' 
#' # 提取指定tau下的组间比较结果
#' comparison <- get_rmdor_component(results, "fixedtau_comparison")
#' difference <- comparison$difference  # 差值结果
#' ratio <- comparison$ratio            # 比值结果
#'
#' @export
get_rmdor_component <- function(results, component) {
  valid_components <- c("arm1_maxtau", "arm0_maxtau", "arm1_fixedtau", "arm0_fixedtau",
                        "maxtau_comparison", "fixedtau_comparison", "tau_info", 
                        "variable_info", "fits")
  
  if (!component %in% valid_components) {
    stop("无效的组件名称。可用组件: ", paste(valid_components, collapse = ", "))
  }
  
  if (!component %in% names(results)) {
    stop("结果对象中不存在组件: ", component)
  }
  
  return(results[[component]])
}

#' 生成RMDOR结果的表格形式
#'
#' 将RMDOR结果转换为易于报告的数据框格式
#'
#' @param results calc_RMDOR函数返回的结果对象
#' @param digits 显示的小数位数，默认为3
#' @param z_digits Z值显示的小数位数，默认为2
#'
#' @return 包含主要结果的数据框
#' @export
rmdor_to_table <- function(results, digits = 3, z_digits = 2) {
  # 格式化函数
  format_stat <- function(est, z, p, digits, z_digits) {
    ci_lower <- est - 1.96 * (est/z)
    ci_upper <- est + 1.96 * (est/z)
    ci_str <- sprintf("%.*f (%.*f~%.*f)", digits, est, digits, ci_lower, digits, ci_upper)
    z_str <- sprintf("%.*f", z_digits, z)
    p_str <- ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
    return(list(est_ci = ci_str, z = z_str, p = p_str))
  }
  
  format_comparison <- function(comp, type, digits, z_digits) {
    if (type == "difference") {
      est <- comp$difference["estimate"]
      z <- comp$difference["z"]
      p <- comp$difference["p_value"]
      ci_lower <- comp$difference["ci_lower"]
      ci_upper <- comp$difference["ci_upper"]
    } else {
      est <- comp$ratio["estimate"]
      z <- comp$ratio["z"]
      p <- comp$ratio["p_value"]
      ci_lower <- comp$ratio["ci_lower"]
      ci_upper <- comp$ratio["ci_upper"]
    }
    
    ci_str <- sprintf("%.*f (%.*f~%.*f)", digits, est, digits, ci_lower, digits, ci_upper)
    z_str <- sprintf("%.*f", z_digits, z)
    p_str <- ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
    return(list(est_ci = ci_str, z = z_str, p = p_str))
  }
  
  # 单组结果
  arm1_maxtau <- format_stat(results$arm1_maxtau["estimate"], 
                             results$arm1_maxtau["z"], 
                             results$arm1_maxtau["p_value"], digits, z_digits)
  
  arm0_maxtau <- format_stat(results$arm0_maxtau["estimate"], 
                             results$arm0_maxtau["z"], 
                             results$arm0_maxtau["p_value"], digits, z_digits)
  
  arm1_fixedtau <- format_stat(results$arm1_fixedtau["estimate"], 
                               results$arm1_fixedtau["z"], 
                               results$arm1_fixedtau["p_value"], digits, z_digits)
  
  arm0_fixedtau <- format_stat(results$arm0_fixedtau["estimate"], 
                               results$arm0_fixedtau["z"], 
                               results$arm0_fixedtau["p_value"], digits, z_digits)
  
  # 组间比较结果
  diff_maxtau <- format_comparison(results$maxtau_comparison, "difference", digits, z_digits)
  ratio_maxtau <- format_comparison(results$maxtau_comparison, "ratio", digits, z_digits)
  diff_fixedtau <- format_comparison(results$fixedtau_comparison, "difference", digits, z_digits)
  ratio_fixedtau <- format_comparison(results$fixedtau_comparison, "ratio", digits, z_digits)
  
  # 创建结果数据框
  table_result <- data.frame(
    Analysis = c("试验组RMDOR(最大τ)", "对照组RMDOR(最大τ)", 
                 "试验组RMDOR(指定τ)", "对照组RMDOR(指定τ)",
                 "组间差值(最大τ)", "组间比值(最大τ)",
                 "组间差值(指定τ)", "组间比值(指定τ)"),
    Estimate_CI = c(arm1_maxtau$est_ci, arm0_maxtau$est_ci, 
                    arm1_fixedtau$est_ci, arm0_fixedtau$est_ci,
                    diff_maxtau$est_ci, ratio_maxtau$est_ci, 
                    diff_fixedtau$est_ci, ratio_fixedtau$est_ci),
    Z_Value = c(arm1_maxtau$z, arm0_maxtau$z, arm1_fixedtau$z, arm0_fixedtau$z,
                diff_maxtau$z, ratio_maxtau$z, diff_fixedtau$z, ratio_fixedtau$z),
    P_Value = c(arm1_maxtau$p, arm0_maxtau$p, arm1_fixedtau$p, arm0_fixedtau$p,
                diff_maxtau$p, ratio_maxtau$p, diff_fixedtau$p, ratio_fixedtau$p),
    Tau = c(round(results$tau_info$arm1_maxtau, digits),
            round(results$tau_info$arm0_maxtau, digits),
            round(results$tau_info$comparison_tau, digits),
            round(results$tau_info$comparison_tau, digits),
            round(results$tau_info$arm1_maxtau, digits),
            round(results$tau_info$arm1_maxtau, digits),
            round(results$tau_info$comparison_tau, digits),
            round(results$tau_info$comparison_tau, digits))
  )
  
  return(table_result)
}

#########示例############
# 基本使用（使用默认变量名）
result <- calc_RMDOR(data)
print(result)

# 查看特定结果
get_rmdor_component(result, "arm1_maxtau")
get_rmdor_component(result, "fixedtau_comparison")

# 生成表格
table_result <- rmdor_to_table(result)
print(table_result)