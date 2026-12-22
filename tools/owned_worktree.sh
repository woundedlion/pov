# shellcheck shell=bash
# Print an absolute, normalized path. Accept paths that do not exist.
checkout_path() {
  local path=$1
  [ -n "$path" ] || return 1
  if command -v cygpath >/dev/null 2>&1; then
    path="$(cygpath -au -- "$path")" || return 1
  fi
  realpath -m -- "$path"
}
# prepare_owned_worktree <repo> <target> <revision> <owner-file> <label>
# Create a detached worktree with an owner marker in its Git directory.
# Force-check out revision in an existing worktree only if the marker matches.
# Use label to identify the caller in refusal messages.
prepare_owned_worktree() {
  local repo=$1 target revision=$3 owner=$4 label=$5 admin common root entry registered=0
  target="$(checkout_path "$2")" || return 1
  common="$(checkout_path "$(git -C "$repo" rev-parse --path-format=absolute --git-common-dir)")" || return 1
  root="$(checkout_path "$(git -C "$repo" rev-parse --show-toplevel)")" || return 1
  if [ ! -e "$target" ] && [ ! -L "$target" ]; then
    git -C "$repo" worktree add --quiet --detach --force "$target" "$revision" || return 1
    admin="$(git -C "$target" rev-parse --absolute-git-dir)" || return 1
    printf '%s\n' "$target" > "$admin/$owner"
    return
  fi
  while IFS= read -r -d '' entry; do
    if [[ "$entry" == 'worktree '* ]] && [ "$(checkout_path "${entry#worktree }")" = "$target" ]; then
      registered=1
    fi
  done < <(git -C "$repo" worktree list --porcelain -z)
  if [ "$registered" != 1 ] || [[ "$root/" == "$target/"* ]] ||
     [ "$target" = "$(dirname "$common")" ] ||
     ! admin="$(git -C "$target" rev-parse --absolute-git-dir)" ||
     [ "$(checkout_path "$(dirname "$admin")")" != "$common/worktrees" ] ||
     [ ! -f "$admin/gitdir" ] || [ "$(checkout_path "$(cat "$admin/gitdir")")" != "$target/.git" ] ||
     [ ! -f "$admin/$owner" ] || [ "$(checkout_path "$(cat "$admin/$owner")")" != "$target" ]; then
    echo "$label: refusing to reuse unowned checkout $target" >&2
    return 1
  fi
  git -C "$target" checkout --quiet --detach --force "$revision"
}
