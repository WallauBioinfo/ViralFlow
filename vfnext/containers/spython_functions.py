import os
import subprocess


def get_repository(repository_list):
    containers_name_list = []
    with open(repository_list, "r") as containers:
        file = containers.readlines()
        for container in file:
            container = container.strip()
            if not container:
                continue

            # Full reference, e.g. quay.io/wallaulabs/amd64-edirect:1.1.0
            parts = container.split("/")
            organization = parts[1]  # wallaulabs
            image_filename = parts[2]  # amd64-edirect:1.1.0
            # Drop the architecture prefix at the first hyphen only, so an image
            # name that contains a hyphen of its own survives intact.
            container_version = image_filename.split("-", 1)[1]  # edirect:1.1.0
            full_repo = container
            containers_name_list.append((organization, container_version, full_repo))
    return containers_name_list


def container_pull(containers_dir, containers_name_list):
    for container in containers_name_list:
        container_version = container[1]
        full_repo = container[2]
        print(
            f"Downloading container {container_version}. This could be take a while. Please Wait ..."
        )
        subprocess.run(
            [
                "singularity",
                "pull",
                "-F",
                f"{container_version}.sif",
                f"docker://{full_repo}",
            ],
            cwd=containers_dir,
            check=True,
        )


def check_containers(containers_name_list, downloaded_list):
    download_list = os.scandir(downloaded_list)
    container_download_list = [container.name for container in download_list]
    missing_containers = []
    for cont in containers_name_list:
        # cont is (organization, container_version, full_repo)
        expected_file = f"{cont[1]}.sif"
        if expected_file not in container_download_list:
            missing_containers.append(cont)
    return missing_containers


def containers_routine_pull(
    missing_containers_list, containers_dir, containers_names_list
):
    lost_containers = missing_containers_list
    attempts = len(lost_containers) * 3
    last_error = None
    while lost_containers and attempts > 0:
        try:
            container_pull(containers_dir, lost_containers)
        except subprocess.CalledProcessError as error:
            last_error = error
        lost_containers = check_containers(containers_names_list, containers_dir)
        attempts -= 1
    if lost_containers:
        names = ", ".join(container[1] for container in lost_containers)
        raise RuntimeError(
            f"Failed to download containers after retries: {names}"
        ) from last_error
