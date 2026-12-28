# 第 266 轮输入、交叉审计和复算

2026-12-28。沿用 [第 265 轮](../physical-lozenge265/README.md) 的[固定公开版本](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/5b26830e4c4fbd77affd0e972f2a84f22ba09479/research/physical-lozenge265-2026-12-15)。同一原裸史、普通全尾 S1 有界支，固定正长，GLR 另需 SEC 的正峰与开窗消失。

* [GLR1–24](README.md) 把普通时间缺口检验送到相接的横臂。前后两次横向接触保留输出全范数。首根生成的全部序理想在首部消失，固定有限秩上确界由未标记热权上控。第二证用短盒先定秩，再把二范误差对所有长盒一致传递。[程序](check.py) 复算 240 张自适应表、72 个相接圆、79 个留隙对照、144 张有理表、192 个限序和 1,750 个指数比较。[40 条有限引理](Audit.lean)。
* [GLR25–36](README.md) 先按两框分离秩、再用镜像与横向热列，固定框宽下只查普通半圆的三条线。[程序](frames.py) 用 255 张表的 9,180 组截断及 120 张镜框表的 2,160 组门槛。已由主入口调用。
* [KLD1–27](../physical-kaleido266/README.md) 沿用第 265 轮的普通有界支。补份最高整数动量若非零，指定热长余谱须超过该动量组重数的 \(49/60\)。按相容两臂 Gram 与实投影逐式核对，纯虚检验用短空间长热程。[程序](../physical-kaleido266/check.py) 和 [28 条有限引理](../physical-kaleido266/Audit.lean)。

两个目录各运行 `OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean`。Lean 只验证相应有限引理。脚本无生产采样，三座冻结库未改。未获得实际 Wilson 概率的上端或指定相统一质量隙。

核对十一组登记源与[公开分支](../physical-incidence258/INPUT.md)，沿用 [OpenAI 数学历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md) 及[方法比较](../physical-relay228/WATCH.md)。本轮没有新增外部定理输入。
