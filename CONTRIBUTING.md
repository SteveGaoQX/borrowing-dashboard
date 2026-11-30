# 一起改这个仓库：开 PR 就是认领

写给仓库的协作者（Jiayue、Zhenyu、Lang Lang、Sijia 等有写权限的同学）。

**一句话：** 想做哪一行的哪件事，就从 `main` 开一个分支、在 GitHub 上开 PR（还没写完就先开草稿 PR）。PR 开着，就表示这一行有人在做，
状态总表会自动显示。做完把 PR 改成可以审核；Steve 这边在 Mac mini 上跑完全套测试、自己核对、再让 Codex 审一遍，没问题就合进
`main`。`main` 设了保护，直接推送会被拒绝。

## 1. 动手之前：看状态总表，开 PR 认领

1. 看状态总表 https://github.com/SteveGaoQX/borrowing-dashboard/blob/status/STATUS.md 的 **谁在做** 一列：它列出改了这一行
   文件夹的、还开着的 PR。空着表示现在没人在做；有人的话，先和他 / 她或者 Steve 商量，别两个人做同一件事。
2. **认领 = 开 PR。** 从 `main` 开一个分支，先提交一点东西（比如在这一行的 `codebase/methods/<行号>_<名字>/` 里加一个文件，写清打算
   做什么），然后在 GitHub 上开 PR；还没写完就选 **Create draft pull request**。PR 标题写清楚行号、终点和要做的事，例如
   “A8b: calibrated power prior 的 binary 版本，复现 Pan 2017 的 Table 3”。
   - 状态总表按 PR 改了哪些 `codebase/methods/<行号>_<名字>/` 文件夹来认行。只改共享文件（引擎、登记表、脚本等）的 PR 列在表下面的
     “其他开着的 PR”。
   - 不用再在 `status.json` 里加 `claims`。以前加过的照样显示，做完、合进 `main` 时由合并的人删掉。
   - PR 合并或者关闭以后，“谁在做”里就自动没有了。谁做过什么留在 git 历史和 `updated_by` 里。
3. 状态总表和完整清单（`status` 分支）由 GitHub 自动重建：`main` 每次有新提交、PR 每次开关或更新，都会重建一次。**不要手改**；
   Google 表已经不再刷新。

## 2. 在 GitHub 上同步的步骤

第一次：

```bash
git clone git@github.com:SteveGaoQX/borrowing-dashboard.git    # 没设 SSH key 就用 https://github.com/SteveGaoQX/borrowing-dashboard.git
cd borrowing-dashboard
```

每做一件事，开一个新分支：

```bash
git switch main
git pull                                    # 先拿到最新的 main
git switch -c <名字>/<行号>-<简述>          # 例如 jiayue/A8b-cpp-binary、zhenyu/A8-elastic-runs
# 改代码，小步提交，提交说明写清楚改了什么
git push -u origin <分支名>
```

然后在 GitHub 网页上点 “Compare & pull request”，base 选 `main`，按模板把说明填完。

PR 开着的时候 `main` 又更新了：

```bash
git fetch origin
git rebase origin/main
git push --force-with-lease                 # 只对自己的分支这样做
```

之后：

- GitHub 自动测试（R 的 testthat 和 Python 的 pytest，大约 25 分钟）会自己跑，变红了先自己看。本地能跑就先跑：R 在 `engines/`
  下 `Rscript -e 'testthat::test_dir("tests/testthat", filter = "<方法>")'`，Python 用 `pytest tests/test_<方法>.py`；跑不起来也没关系。
- Steve 这边把你的分支拉到 Rockfish，跑全套测试（包括 Stan 和 JAGS），自己核对，再让 Codex 审一遍；有问题在 PR 里留言，没问题就合进
  `main`。**合并由 Steve 这边做**：PR 要他批准才能合。
- 一个 PR 只做一件事（一个方法的一个终点，或者一处修改），好审也好合。
- 在 Rockfish 上跑东西的话：组里 `/scratch4` 的文件个数快到上限了（2026-11-10 是 97%）。自己建 R 库（`rockfish/setup_env.slurm`）
  会新建两万多个文件，先问 Steve；别另装一整套 Python 环境，用完的输出及时删。

## 3. 每次同步要更新什么

### 3.1 复现或实现一个方法（方法文件夹里）

都在 `codebase/methods/<行号>_<名字>/` 下：

| 文件 | 写什么 |
|---|---|
| `code/` | 代码本身。从论文附件或作者代码改来的，保留原来的写法，改动另外写明。 |
| `code/SOURCE.md` | 代码从哪来（论文附件的哪个文件、作者仓库的哪个版本，或者自己写的），改了什么，为什么改。 |
| `README.md` | 方法是什么，依据论文的哪几条公式，怎么跑（一条命令），做完了什么，还缺什么。 |
| `runs/<k>/` | 每个复现结果一个子文件夹：`input.json`（数据）、`params.json`（超参数和种子）、`expected.json`（论文里的数字，写明哪张表哪一格）、`actual.json`（我们算出来的）、`CHECK.md`（差多少、容差多少、对没对上）。 |
| `HYPERPARAMS.md` | 定了哪些默认值，依据是什么。 |
| `status.json` | 这一行在表里显示的内容，见下面。 |

`status.json` 里至少要动这些字段：

- `codebase_links`、`local_status`、`local_path`：代码在哪；
- `confirm_status` 和 `confirm_evidence`：在哪台机器、哪天、用什么命令跑通了一个小例子，结果是什么；
- `validation_by_endpoint`、`validation_evidence`：每个终点和什么对过，数字是多少；
- `validation_summary_en`：改了 `validation_by_endpoint` 里哪个终点，同一个提交里就把这个终点的英文短摘要也改掉。一句话，30 个词以内，说和什么对过、结果怎样，比如 "Matches the closed-form posterior to 1e-12, including the a0 = 0 and 1 limits."；Borrowing Studio 的方法列表在核对状态旁边显示这句话；
- `endpoint_gaps`、`todos`：做完的删掉，新发现的加上；
- `updated`、`updated_by`（写“名字 + 做了什么”）；不用写 `claims`，开着的 PR 就是认领。

解释性的字段用平白的中文写：先说结论，再说为什么；待办写清楚做什么、在哪里做、做到什么程度算完成。状态词（`saved`、`validated`
等）照用英文，含义见共享表的 Legend 标签页。字段的完整说明在 `codebase/README.md` 的 “status.json” 一节。

### 3.2 接进平台（让 dashboard 能运行它）

除了 3.1，还要：

- 引擎：`engines/R/NN_engine_<方法>.R`。`NN` 用一个新编号：开工前看一眼 `engines/R/` 里已有的编号，把要用的号写进 PR 标题或说明，
  免得两个人用同一个号。
- 登记：在 `src/dynborrow/register/methods.yaml` 里写清终点、参数、默认值，改版本号；需要时改 `src/dynborrow/schemas/`。
- 测试：R 的 `engines/tests/testthat/test-<方法>.R` 和 Python 的 `tests/test_<方法>.py`，要和一个独立的参照比：闭式解、另一份实现，
  或者论文里的表。
- 设计说明：在 `docs/design/` 里对应终点的文档加一节，写模型、默认值、核对了什么、还没做什么。

Zhenyu 2026-11-06 加的生存终点 NPP（提交 `7afe57c`）这几样都有，可以照着看。

### 3.3 不要改的

- `codebase/CHECKLIST.csv` 和 `CHECKLIST.xlsx`：由 `scripts/build_checklist.py` 从各行的 `status.json` 生成，Steve 这边合并以后统一
  重新生成；手改一定会冲突。
- `status` 分支：GitHub 自动任务生成，每次 main 更新后整体替换，不手改。
- `codebase/packages/`：上游代码的快照，不手改。
- 别人认领的行，以及 `docs/TASKS.md`（Steve 这边维护）。

## 4. 要写多具体

标准：**另一个人不用问你，用一条命令就能跑出同样的数字，并且看得出和论文对没对上。** 具体是：

- 论文：作者、年份，第几张表或图、哪一行哪一格；公式写上编号。
- 数字：论文的值、我们的值、差多少、容差（模拟出来的拒绝率用 Monte Carlo 误差，例如 3·√(p(1 − p)/N)），对上还是没对上。
- 运行：命令、种子、重复次数、R 和各个包的版本、在哪台机器上、跑了多久。
- 和论文或作者代码不一样的地方：每一处都写出来，说明为什么。`codebase/methods/A8_elastic_prior/code/` 里每个文件开头的说明（比如
  “Source repairs”）就是这样写的。
- 没做完的：明确写出来，别让人以为已经做完了。

对比一下（第二条是格式示范，尖括号里填你自己的结果）：

- 不够：“elastic prior 复现了论文的表，结果基本一致。”
- 够了：“binary EP1 复现 Jiang 2023 正文 Table 2 场景 1 的一类错误：论文 5.04%，我们 <x>%（<N> 次重复，容差 ±<y> 个百分点），对上了；
  场景 <k> 的把握度论文 <a>%、我们 <b>%，没对上，可能是因为论文没写的 α0，见 `runs/2/CHECK.md`。重跑：
  `Rscript codebase/methods/A8_elastic_prior/runs/2/run.R`，种子 <s>，R <版本>，在 <机器> 上跑了 <时间>。”

## 5. 大家都会改的几个文件

`src/dynborrow/register/methods.yaml`、`src/dynborrow/schemas/__init__.py`、`engines/R/90_run.R`、`docs/design/` 里各终点的文档，
这几个文件好几个人都会改。开 PR 前先 `git rebase origin/main`，在 PR 说明里写上你改了哪几个；有冲突就在 PR 里说一声，Steve
这边帮着合。

有问题找 Steve（Qiuxin Gao）。
