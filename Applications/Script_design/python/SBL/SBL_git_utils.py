import re
import subprocess
import pdb

class SBL_git_utils:

    @staticmethod
    def get_commit_line_summary(commit_hash, date_format="iso"):
        """
        Return a list of strings: 'hash date author <email>'
        If commits is None, returns all commits. Otherwise, restricts to the given hashes.
        """
        try:
            if commit_hash:
                # run git log on specific hashes
                cmd = ["git", "log", "--pretty=format:%H %ad %an <%ae>", f"--date={date_format}", "--no-walk"] + [commit_hash]
            else:
                # run git log on full history
                cmd = ["git", "log", "--pretty=format:%H %ad %an <%ae>", f"--date={date_format}"]

            result = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                check=True
            )
            # we get a list but expect one line
            return result.stdout.strip().splitlines()[0]

        except subprocess.CalledProcessError as e:
            print(f"Error running git log: {e}")
            return []

    @staticmethod
    def get_num_added_lines(commit_hash, extensions=(".py", ".cpp", ".hpp")):
        """
        Return the number of added lines in a given commit hash,
        restricted to certain file extensions.
        """
        try:
            result = subprocess.run(
                ["git", "show", "--numstat", "--format=", commit_hash],
                capture_output=True,
                text=True,
                check=True
            )

            added_lines = 0
            for line in result.stdout.strip().splitlines():
                parts = line.split("\t")
                if len(parts) == 3:
                    insertions, deletions, filename = parts
                    if insertions.isdigit() and filename.endswith(extensions):
                        added_lines += int(insertions)

            return added_lines

        except subprocess.CalledProcessError as e:
            print(f"Error processing commit {commit_hash}: {e}")
            return None

    @staticmethod
    def get_commits_name_date_lines(commit_log, extensions):
        """
        Process a list of commits and return a dict {commit_hash: added_lines}.
        """

        info = {}

        for line in commit_log:
            rem = re.search(r"^commit\s+([0-9a-f]{7,40})", line)
            if not rem:
                continue

            hash = rem.group(1)
            num_lines = SBL_git_utils.get_num_added_lines(hash, extensions)

            line_summary = SBL_git_utils.get_commit_line_summary(hash)
            parts = re.split(r"\s+", line_summary)

            info[hash] = (parts[4], parts[1], num_lines)
        return info
