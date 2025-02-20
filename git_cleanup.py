import os
import subprocess

def add_to_gitignore(patterns):
    """Adds patterns to the .gitignore file. Creates the file if it doesn't exist."""

    gitignore_path = ".gitignore"

    # Check if .gitignore exists, create if not
    if not os.path.exists(gitignore_path):
        with open(gitignore_path, "w") as f:
            pass  # Create an empty file

    # Read existing .gitignore content
    existing_patterns = set()  # Use a set to avoid duplicates
    try:
        with open(gitignore_path, "r") as f:
            for line in f:
                pattern = line.strip()
                if pattern and not pattern.startswith("#"):  # Ignore empty lines and comments
                    existing_patterns.add(pattern)
    except FileNotFoundError:
        pass  # .gitignore doesn't exist yet

    # Add new patterns, skipping duplicates and existing ones
    with open(gitignore_path, "a") as f:
        for pattern in patterns:
            if pattern not in existing_patterns:
                f.write(pattern + "\n")

def configure_line_endings(system_type):
    """Configures Git line endings based on the operating system."""

    if system_type.lower() == "windows":
        autocrlf_value = "true"
    elif system_type.lower() == "linux" or system_type.lower() == "macos":
        autocrlf_value = "input"
    else:
        print("Invalid system type.  Using 'input' (Linux/macOS default).")
        autocrlf_value = "input"

    try:
        subprocess.run(["git", "config", "--global", "core.autocrlf", autocrlf_value], check=True)
        print(f"Git line endings configured for {system_type}.")
    except subprocess.CalledProcessError as e:
        print(f"Error configuring line endings: {e}")


def main():
    """Main function to handle Git cleanup and configuration."""

    # 1. Add to .gitignore
    patterns_to_ignore = [
        "AppData/",
        "Application Data/",
        "Cookies/",
        "Local Settings/",
        "My Documents/",  # Or "Documents/" if you want to ignore all Documents
        "NetHood/",
        "PrintHood/",
        "Recent/",
        "SendTo/",
        "Start Menu/",
        "Templates/",
        ".vscode/",  # Exclude VS Code settings
        ".snap/",  # Exclude SNAP settings
        ".ipython/",  # Exclude iPython settings
        ".lesshst",
        ".dbus-keyrings",
        ".gitconfig",
        ".idl",
        "*.exe",  # Exclude executables
        "*.jlf",
        "*.jmars",
        "*.vr",
        "*.ini",
        "*.txt",
        "*.pptx",
        "*.csv",
        # ... Add any other directories/files listed in your git status
    ]
    add_to_gitignore(patterns_to_ignore)
    print(".gitignore updated.")

    # 2. Configure line endings
    system_type = input("Enter your operating system (Windows, Linux, macOS): ")
    configure_line_endings(system_type)


    # 3. Stage .gitignore
    try:
        subprocess.run(["git", "add", ".gitignore"], check=True)
        print(".gitignore staged.")
    except subprocess.CalledProcessError as e:
        print(f"Error staging .gitignore: {e}")

    # 4. Commit .gitignore
    try:
        subprocess.run(["git", "commit", "-m", "Added .gitignore to exclude system and other files"], check=True)
        print(".gitignore committed.")
    except subprocess.CalledProcessError as e:
        print(f"Error committing .gitignore: {e}")

    # 5. Ask user to stage and commit their code changes
    input("Now, stage your code changes using 'git add <files>' and commit using 'git commit -m \"Your message\"'. Press Enter to continue...")

    # 6. Push
    branch_name = input("Enter the name of your branch to push (e.g., main, my_changes): ")
    try:
        subprocess.run(["git", "push", "origin", branch_name], check=True)
        print(f"Changes pushed to branch {branch_name}.")
    except subprocess.CalledProcessError as e:
        print(f"Error pushing changes: {e}")



if __name__ == "__main__":
    main()