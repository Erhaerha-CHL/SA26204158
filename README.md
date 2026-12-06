# SA26204158

统计计算课程的 R 包，实现**两样本 Cramér–von Mises 检验**：把合并样本的秩作为统计量的基础，用置换方法构造零分布。

包内提供两种实现——纯 R 的统计量计算，以及用 Rcpp 写的置换检验。两者公式相同、结果一致，差别在速度。

## 安装

```r
# 首次安装需要 devtools
# install.packages("devtools")
devtools::install_github("Erhaerha-CHL/SA26204158")
```

因为包含 C++ 代码，编译需要工具链：

- **macOS**：`xcode-select --install`
- **Windows**：安装与 R 版本匹配的 [Rtools](https://cran.r-project.org/bin/windows/Rtools/)
- **Linux**：`sudo apt-get install r-base-dev`

## 函数

| 函数 | 实现 | 作用 |
| --- | --- | --- |
| `cvmStat(x, y)` | R | 计算两样本 Cramér–von Mises 统计量 |
| `cvmTestC(x, y, B = 999)` | C++（Rcpp） | 置换检验，返回统计量、p 值和置换次数 |

### 统计量

设 $r_1 < \dots < r_n$ 为 `x` 样本在合并样本中的秩，$s_1 < \dots < s_m$ 为 `y` 样本的秩，记

$$
U = n\sum_{i=1}^{n}(r_i - i)^2 + m\sum_{j=1}^{m}(s_j - j)^2
$$

则统计量为

$$
W^2 = \frac{U}{nm(n+m)} - \frac{4mn - 1}{6(m+n)}
$$

$W^2$ 偏大时倾向于认为两个样本来自不同的分布。并列观测按平均秩处理。

### 示例

```r
library(SA26204158)
set.seed(1)

x <- rnorm(20)
y <- rnorm(20, mean = 1)   # 均值偏移一个标准差

# 只算统计量
cvmStat(x, y)

# 置换检验，B 为置换次数
cvmTestC(x, y, B = 999)
#> $statistic
#> [1] 0.8875
#> $p.value
#> [1] 0.004
#> $B
#> [1] 999
```

p 值按 $(1+k)/(B+1)$ 计算，$k$ 是不小于观测值的置换次数，因此不会出现 0。结果依赖随机数，复现需先 `set.seed()`。

## 文档

```r
vignette("intro",    package = "SA26204158")  # 函数用法与 R / C++ 速度对比
vignette("homework", package = "SA26204158")  # 本学期十一次课后作业
```

- **intro**：两个函数的用法、参数含义、置换检验的直觉，以及与纯 R 实现的性能比较。
- **homework**：按日期编排的全部课程作业，含题目原文与解答代码。

也可以直接看在线版本：

- [Introduction](https://github.com/Erhaerha-CHL/SA26204158/blob/main/vignettes/intro.Rmd)
- [Homework Collection](https://github.com/Erhaerha-CHL/SA26204158/blob/main/vignettes/homework.Rmd)

## 检查状态

```
R CMD check: 0 errors | 0 warnings | 0 notes
```

## 许可

GPL-3
