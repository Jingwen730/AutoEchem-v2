def send_slack_message(message: str):
    '''
    Send a message to Slack channel
    :param message:
    :return:
    '''
    import requests
    payload = '{"text":"%s"}' %message
    response = requests.post(
        'https://hooks.slack.com/services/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',
        data=payload
    )
    print(response.text)
def main(message_text: str):
    '''
    main function where we can build the logic
    :param message_text:
    :return:
    '''
    send_slack_message(message=message_text)

if __name__=='__main__':
    import argparse
    parser1 = argparse.ArgumentParser(description='Send message to Slack')
    parser1.add_argument('--message','-m', type=str,default='')
    args = parser1.parse_args()
    msg =args.message

    if len(msg) >0:
        main(msg)
    else:
        print('Input the message!')


