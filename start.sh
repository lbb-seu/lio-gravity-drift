#!/usr/bin/env bash

set -Eeuo pipefail

PROJECT_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "$PROJECT_ROOT"

require_command() {
  local command_name="$1"
  if ! command -v "$command_name" >/dev/null 2>&1; then
    printf '缺少命令：%s\n' "$command_name" >&2
    exit 1
  fi
}

ensure_node_dependencies() {
  require_command node
  require_command npm

  if [[ ! -x node_modules/.bin/vitepress ]]; then
    printf '首次启动，正在安装文档依赖...\n'
    npm ci
  fi
}

start_docs() {
  ensure_node_dependencies
  exec npm run docs:dev
}

enter_lio_lab_shell() {
  require_command docker
  if ! docker ps --format '{{.Names}}' | grep -qx 'lio-lab'; then
    printf '容器 lio-lab 未运行，请先在 /home/lbb/container_home/lio 中启动容器\n' >&2
    exit 1
  fi
  exec docker exec -it -w /project lio-lab bash --rcfile /opt/lio/bashrc -i
}

print_menu() {
  printf '%s\n' \
    '项目统一启动入口' \
    '' \
    '  1) VitePress 文档站' \
    '  2) 进入 lio-lab 容器（/project）' \
    '' \
    '后续核心服务应从第 3 项开始登记在此脚本中。'
}

show_help() {
  print_menu
  printf '%s\n' \
    '' \
    '用法：' \
    '  ./start.sh          打开交互式启动菜单' \
    '  ./start.sh 1        启动 VitePress 文档站' \
    '  ./start.sh docs     启动 VitePress 文档站' \
    '  ./start.sh 2        进入 lio-lab 容器交互终端（工作目录 /project）' \
    '  ./start.sh shell    进入 lio-lab 容器交互终端（工作目录 /project）' \
    '  ./start.sh --list   查看可启动服务'
}

selection="${1:-}"

if [[ -z "$selection" ]]; then
  print_menu
  printf '\n请选择启动项 [1]: '
  read -r selection
  selection="${selection:-1}"
fi

case "$selection" in
  1 | docs | docs:dev)
    start_docs
    ;;
  2 | shell | container-shell)
    enter_lio_lab_shell
    ;;
  --list)
    print_menu
    ;;
  -h | --help)
    show_help
    ;;
  *)
    printf '未知启动项：%s\n\n' "$selection" >&2
    show_help >&2
    exit 2
    ;;
esac
